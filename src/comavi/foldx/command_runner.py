"""Bounded, isolated subprocess execution for FoldX commands."""

from __future__ import annotations

import hashlib
import os
import signal
import subprocess
import threading
import time
from dataclasses import dataclass
from pathlib import Path
from typing import BinaryIO

from .errors import FoldXExecutionError
from .execution_models import FoldXCommandRecord, FoldXCommandStatus

_READ_CHUNK_BYTES = 64 * 1024
_THREAD_JOIN_SECONDS = 5.0


@dataclass(frozen=True, slots=True)
class FoldXCommandCapture:
    """Command record plus sanitized bounded text retained for audit."""

    record: FoldXCommandRecord
    stdout_text: str
    stderr_text: str


class _BoundedStreamCollector:
    """Drain one subprocess stream while retaining only a bounded prefix."""

    def __init__(self, limit_bytes: int) -> None:
        self.limit_bytes = limit_bytes
        self.buffer = bytearray()
        self.byte_count = 0
        self.digest = hashlib.sha256()
        self.read_error: str | None = None

    def consume(self, stream: BinaryIO) -> None:
        try:
            while True:
                chunk = stream.read(_READ_CHUNK_BYTES)
                if not chunk:
                    break
                self.byte_count += len(chunk)
                self.digest.update(chunk)
                remaining = self.limit_bytes - len(self.buffer)
                if remaining > 0:
                    self.buffer.extend(chunk[:remaining])
        except OSError as exc:  # pragma: no cover - operating-system failure
            self.read_error = f"stream read failed: {exc}"
        finally:
            try:
                stream.close()
            except OSError:
                pass

    @property
    def truncated(self) -> bool:
        return self.byte_count > len(self.buffer)

    @property
    def sha256(self) -> str:
        return self.digest.hexdigest()

    def text(self) -> str:
        value = bytes(self.buffer).decode("utf-8", errors="replace")
        if self.truncated:
            value += "\n[COMAVI LOG TRUNCATED]\n"
        if self.read_error:
            value += f"\n[COMAVI {self.read_error}]\n"
        return value


def run_foldx_command(
    binary: str | Path,
    arguments: tuple[str, ...],
    *,
    working_directory: str | Path,
    step_id: str,
    command_name: str,
    expected_outputs: tuple[str, ...] = (),
    timeout_seconds: float = 1800.0,
    output_limit_bytes: int = 5_000_000,
) -> FoldXCommandCapture:
    """Run one FoldX command with bounded logs and no shell interpolation."""

    if timeout_seconds <= 0:
        raise FoldXExecutionError("timeout_seconds must be positive")
    if output_limit_bytes <= 0:
        raise FoldXExecutionError("output_limit_bytes must be positive")
    executable = Path(binary).expanduser().resolve()
    if not executable.is_file() or executable.is_symlink():
        raise FoldXExecutionError(
            f"FoldX executable is missing or unsafe: {executable}"
        )
    root = Path(working_directory).resolve()
    if not root.is_dir() or root.is_symlink():
        raise FoldXExecutionError(
            f"FoldX working directory is missing or unsafe: {root}"
        )

    before = _regular_file_names(root)
    stdout_capture = _BoundedStreamCollector(output_limit_bytes)
    stderr_capture = _BoundedStreamCollector(output_limit_bytes)
    started = time.monotonic()
    try:
        process = subprocess.Popen(
            [str(executable), *arguments],
            cwd=root,
            stdin=subprocess.DEVNULL,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            env=None,
            start_new_session=os.name == "posix",
        )
    except OSError as exc:
        raise FoldXExecutionError(
            f"could not start FoldX command {command_name}: {exc}"
        ) from exc
    if process.stdout is None or process.stderr is None:  # pragma: no cover
        process.kill()
        raise FoldXExecutionError("FoldX subprocess pipes were not created")

    stdout_thread = threading.Thread(
        target=stdout_capture.consume,
        args=(process.stdout,),
        daemon=True,
        name=f"{step_id}-stdout",
    )
    stderr_thread = threading.Thread(
        target=stderr_capture.consume,
        args=(process.stderr,),
        daemon=True,
        name=f"{step_id}-stderr",
    )
    stdout_thread.start()
    stderr_thread.start()

    timed_out = False
    try:
        return_code = process.wait(timeout=timeout_seconds)
    except subprocess.TimeoutExpired:
        timed_out = True
        _kill_process_tree(process)
        try:
            return_code = process.wait(timeout=_THREAD_JOIN_SECONDS)
        except subprocess.TimeoutExpired:  # pragma: no cover - defensive
            process.kill()
            return_code = process.wait()

    _join_reader(stdout_thread, process.stdout)
    _join_reader(stderr_thread, process.stderr)
    duration = time.monotonic() - started
    after = _regular_file_names(root)
    observed = tuple(sorted(after - before))
    status = (
        FoldXCommandStatus.TIMED_OUT
        if timed_out
        else (
            FoldXCommandStatus.SUCCESS
            if return_code == 0
            else FoldXCommandStatus.FAILED
        )
    )
    aliases = (
        (str(executable), "<FOLDX_BINARY>"),
        (str(root), "<FOLDX_WORKDIR>"),
    )
    stdout_text = _sanitize_text(stdout_capture.text(), aliases)
    stderr_text = _sanitize_text(stderr_capture.text(), aliases)
    record = FoldXCommandRecord(
        step_id=step_id,
        command_name=command_name,
        arguments=arguments,
        status=status,
        return_code=return_code,
        timed_out=timed_out,
        duration_seconds=duration,
        stdout_sha256=stdout_capture.sha256,
        stderr_sha256=stderr_capture.sha256,
        stdout_bytes=stdout_capture.byte_count,
        stderr_bytes=stderr_capture.byte_count,
        stdout_truncated=stdout_capture.truncated,
        stderr_truncated=stderr_capture.truncated,
        expected_outputs=expected_outputs,
        observed_outputs=observed,
    )
    return FoldXCommandCapture(
        record=record,
        stdout_text=stdout_text,
        stderr_text=stderr_text,
    )


def _kill_process_tree(process: subprocess.Popen[bytes]) -> None:
    if process.poll() is not None:
        return
    if os.name == "posix":
        try:
            os.killpg(process.pid, signal.SIGKILL)
            return
        except (ProcessLookupError, PermissionError):
            pass
    process.kill()


def _join_reader(thread: threading.Thread, stream: BinaryIO) -> None:
    thread.join(timeout=_THREAD_JOIN_SECONDS)
    if thread.is_alive():  # pragma: no cover - requires a misbehaving child pipe
        try:
            stream.close()
        except OSError:
            pass
        thread.join(timeout=_THREAD_JOIN_SECONDS)


def _regular_file_names(root: Path) -> set[str]:
    names: set[str] = set()
    for path in root.iterdir():
        if path.is_file() and not path.is_symlink():
            names.add(path.name)
    return names


def _sanitize_text(
    value: str,
    aliases: tuple[tuple[str, str], ...],
) -> str:
    sanitized = value
    for source, replacement in aliases:
        if source:
            sanitized = sanitized.replace(source, replacement)
    return sanitized
