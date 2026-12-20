FROM python:3.15-slim AS build

COPY --from=ghcr.io/astral-sh/uv:latest /uv /uvx /bin/
COPY pyproject.toml uv.lock README.md ./
COPY src/ ./src/
RUN uv build --wheel --out-dir /dist


FROM python:3.15-slim AS runtime

COPY --from=build /dist/*.whl /tmp/
RUN pip install --no-cache-dir /tmp/*.whl \
    && rm -rf /tmp/*.whl
COPY src/bin/muscle-linux-x86.v* /src/bin/
RUN chmod +x /src/bin/*

ENTRYPOINT ["python", "-m", "refine_msa"]

