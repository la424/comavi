# COMAVI v9 Spaces / Docker Lite (Zero-FoldX, 100% Open-Source)
#
# Bundles ONLY open-source `comavi[ui]` (geometry/QC/feature triage + multi-system
# summary + 3Dmol.js viewer) with optional MIT-licensed ThermoMPNN/StaB-ddG sidecar
# hooks. Proprietary FoldX binaries are strictly excluded from this image.

FROM python:3.11-slim

ENV PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1 \
    PIP_NO_CACHE_DIR=1 \
    STREAMLIT_SERVER_ADDRESS=0.0.0.0 \
    STREAMLIT_SERVER_PORT=7860 \
    STREAMLIT_SERVER_HEADLESS=true \
    STREAMLIT_BROWSER_GATHER_USAGE_STATS=false

# Create non-root user (required by Hugging Face Spaces)
RUN useradd -m -u 1000 user
WORKDIR /app

# Copy package metadata & source only (exclude proprietary binaries / large local caches)
COPY pyproject.toml ./
COPY docs/v8/README.md ./docs/v8/README.md
COPY src ./src

# Install open-source COMAVI + optional Streamlit UI extra (zero PyTorch / zero FoldX)
RUN pip install --upgrade pip && \
    pip install ".[ui]"

# Optional build arg to prepare a dedicated MIT open-neural sidecar virtualenv
# (disabled by default to keep Spaces Lite CPU image compact and fast to start).
ARG INSTALL_MIT_OPEN_DDG=false
RUN if [ "$INSTALL_MIT_OPEN_DDG" = "true" ]; then \
      python -m venv /opt/venv-open-ddg && \
      /opt/venv-open-ddg/bin/pip install --upgrade pip && \
      /opt/venv-open-ddg/bin/pip install torch --index-url https://download.pytorch.org/whl/cpu && \
      /opt/venv-open-ddg/bin/pip install numpy pandas scipy biopython omegaconf joblib; \
    fi

ENV COMAVI_OPEN_DDG_PYTHON=/opt/venv-open-ddg/bin/python

RUN chown -R user:user /app
USER user

EXPOSE 7860

CMD ["comavi", "ui", "--port", "7860", "--headless"]
