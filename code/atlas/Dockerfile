# Hugging Face Space (Docker SDK). HF retired the native Streamlit SDK, so the
# app runs in this container. Spaces expect the app on app_port (8501, set in
# the README front matter that scripts/push_to_hf_space.py prepends).
FROM python:3.11-slim

# Spaces run containers as uid 1000.
RUN useradd -m -u 1000 user
USER user
ENV HOME=/home/user \
    PATH=/home/user/.local/bin:$PATH \
    PYTHONUNBUFFERED=1 \
    ATLAS_CACHE_DIR=/tmp/atlas_cache

WORKDIR $HOME/app

# Dependencies first, for layer caching.
COPY --chown=user requirements.txt ./requirements.txt
RUN pip install --no-cache-dir --upgrade pip \
    && pip install --no-cache-dir -r requirements.txt

COPY --chown=user . .

EXPOSE 8501
CMD ["streamlit", "run", "app.py", \
     "--server.port=8501", "--server.address=0.0.0.0", "--server.headless=true"]
