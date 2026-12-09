# COMAVI v9.1 Spaces / Docker Deployment — Option A: Full Open-MIT + ISDS-v2 (Zero FoldX)
#
# Bundles 100% open-source `comavi[ui]` (Monomer & Multimer PPI pipelines, 3Dmol.js viewer,
# bundled 2OCJ/1BRS demo presets, Tab 1 -> Tab 2 workspace, ADR 0024 ISDS-v2) together with
# CPU-only PyTorch and official MIT-licensed ThermoMPNN (PNAS 2024) + StaB-ddG (ICML 2025)
# checkpoints (ADR 0023 O3-Scoped).
#
# Proprietary FoldX binaries are strictly excluded from this image.
# Set `--build-arg INSTALL_OPEN_DDG=0` for a lightweight `geometry_only` Lite build.

FROM python:3.11-slim

ARG INSTALL_OPEN_DDG=1
ARG COMAVI_GIT_REF=""
ARG COMAVI_GIT_URL="https://github.com/la424/comavi.git"

ENV PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1 \
    PIP_NO_CACHE_DIR=1 \
    HOME=/home/user \
    COMAVI_OPEN_DDG_PYTHON=/usr/local/bin/python \
    COMAVI_MODELS_DIR=/opt/comavi-models \
    COMAVI_SPACES_MODE=1 \
    STREAMLIT_SERVER_ADDRESS=0.0.0.0 \
    STREAMLIT_SERVER_PORT=7860 \
    STREAMLIT_SERVER_HEADLESS=true \
    STREAMLIT_SERVER_ENABLE_CORS=false \
    STREAMLIT_SERVER_ENABLE_XSRF_PROTECTION=false \
    STREAMLIT_BROWSER_GATHER_USAGE_STATS=false

# System deps (git for MIT model repos, curl for container healthcheck)
RUN apt-get update && \
    apt-get install -y --no-install-recommends git curl ca-certificates && \
    rm -rf /var/lib/apt/lists/*

# Non-root user required by Hugging Face Spaces (UID 1000)
RUN useradd -m -u 1000 user && \
    mkdir -p /app /opt/comavi-models /home/user/.comavi

WORKDIR /app

# Copy local package source (when built from repo root) or fetch via COMAVI_GIT_REF
COPY pyproject.toml ./
COPY docs/v8/README.md ./docs/v8/README.md
COPY src ./src

RUN pip install --upgrade pip && \
    if [ -n "$COMAVI_GIT_REF" ]; then \
      git clone --depth 1 --branch "$COMAVI_GIT_REF" "$COMAVI_GIT_URL" /tmp/comavi-src && \
      pip install "/tmp/comavi-src[ui]" && \
      rm -rf /tmp/comavi-src; \
    else \
      pip install ".[ui]"; \
    fi

# Option A (INSTALL_OPEN_DDG=1): install CPU-only PyTorch + minimal MIT ThermoMPNN & StaB-ddG runtime
RUN if [ "$INSTALL_OPEN_DDG" = "1" ]; then \
      pip install --index-url https://download.pytorch.org/whl/cpu torch && \
      pip install pytorch-lightning omegaconf numpy pandas scipy scikit-learn joblib tqdm torchmetrics && \
      git clone --depth 1 https://github.com/Kuhlman-Lab/ThermoMPNN.git /opt/comavi-models/ThermoMPNN && \
      git clone --depth 1 https://github.com/LDeng0205/StaB-ddG.git /opt/comavi-models/StaB-ddG && \
      test -s /opt/comavi-models/ThermoMPNN/models/thermoMPNN_default.pt && \
      test -s /opt/comavi-models/ThermoMPNN/vanilla_model_weights/v_48_020.pt && \
      test -s /opt/comavi-models/StaB-ddG/model_ckpts/stability_finetuned.pt && \
      test -s /opt/comavi-models/StaB-ddG/model_ckpts/stabddg.pt && \
      rm -rf \
        /opt/comavi-models/ThermoMPNN/.git \
        /opt/comavi-models/ThermoMPNN/.idea \
        /opt/comavi-models/ThermoMPNN/data_all \
        /opt/comavi-models/ThermoMPNN/dataset_splits \
        /opt/comavi-models/ThermoMPNN/examples \
        /opt/comavi-models/ThermoMPNN/images \
        /opt/comavi-models/StaB-ddG/.git \
        /opt/comavi-models/StaB-ddG/data \
        /opt/comavi-models/StaB-ddG/baselines \
        /opt/comavi-models/StaB-ddG/examples; \
    fi

RUN chown -R user:user /app /opt/comavi-models /home/user
USER user

EXPOSE 7860

HEALTHCHECK --interval=30s --timeout=5s --start-period=30s --retries=3 \
    CMD curl -fsS http://localhost:7860/_stcore/health || exit 1

CMD ["comavi", "ui", "--port", "7860", "--headless"]
