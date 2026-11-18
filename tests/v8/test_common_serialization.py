from __future__ import annotations

import unittest
from dataclasses import dataclass

from comavi.domain.common import JsonRecordMixin


@dataclass(frozen=True, slots=True)
class _SetRecord(JsonRecordMixin):
    values: frozenset[str]


class CommonSerializationTests(unittest.TestCase):
    def test_frozenset_serialization_is_canonical(self) -> None:
        record = _SetRecord(frozenset({"zeta", "alpha", "beta"}))
        self.assertEqual(
            record.to_record(),
            {"values": ["alpha", "beta", "zeta"]},
        )


if __name__ == "__main__":
    unittest.main()
