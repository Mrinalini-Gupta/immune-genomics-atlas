FROM python:3.11-slim-bookworm

LABEL org.opencontainers.image.title="Immune Genomics Atlas"
LABEL org.opencontainers.image.description="Portable scientific evidence explorer and verification runtime"
LABEL org.opencontainers.image.authors="Mrinalini Gupta"

ENV PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1 \
    HOME=/tmp

WORKDIR /app

COPY payload/ /app/

USER 10001:10001

RUN python containers/runtime.py verify

EXPOSE 8765

HEALTHCHECK --interval=30s --timeout=5s --start-period=10s \
    CMD python -c "import urllib.request; urllib.request.urlopen('http://127.0.0.1:8765/dashboard/index.html', timeout=3).close()"

CMD ["python", "containers/runtime.py", "serve", "--host", "0.0.0.0", "--port", "8765"]
