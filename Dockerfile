FROM python:3.15-slim AS build

COPY --from=ghcr.io/astral-sh/uv:latest /uv /uvx /bin/

WORKDIR /app

COPY pyproject.toml uv.lock README.md ./

COPY src/ ./src/

RUN uv sync --locked --no-dev --no-install-project

RUN uv build --wheel --out-dir /dist

RUN uv pip install --python /app/.venv/bin/python --no-deps /dist/*.whl


FROM python:3.15-slim AS runtime

WORKDIR /app

COPY --from=build /app/.venv /app/.venv

ENV PATH="/app/.venv/bin:$PATH"

COPY src/bin/muscle-linux-x86.v* ./src/bin/
RUN chmod +x ./src/bin/*

ENTRYPOINT ["python", "-m", "refine_msa"]

