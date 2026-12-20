FROM python:3.12-slim

WORKDIR /app

ENV PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1 \
    PIP_DISABLE_PIP_VERSION_CHECK=1 \
    MPLBACKEND=Agg

COPY pyproject.toml README.md LICENSE ./
COPY src ./src
COPY configs ./configs
COPY tests ./tests
COPY app ./app
COPY data/fixtures ./data/fixtures

RUN pip install --no-cache-dir -e ".[dev,app]"

# Default command runs the offline fixture demo.
# Override examples:
#   docker run --rm xcohort pytest -q
#   docker run --rm xcohort xcohort audit
CMD ["xcohort", "demo", "--outdir", "/tmp/xcohort-demo"]
