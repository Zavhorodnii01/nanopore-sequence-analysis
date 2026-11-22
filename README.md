# Nanopore Sequence Analysis

Nanopore Sequence Analysis is a research application for reviewing sequence annotation results. It has a Python FastAPI backend, a SQLite database and a React frontend.

## Local setup

Install the backend dependencies in a Python virtual environment.

```sh
python -m pip install -r requirements.txt
python -m uvicorn main:app --reload
```

In a second terminal, start the frontend.

```sh
cd frontend
npm ci
npm run dev
```

The SQLite schema is created locally by the application. Reference data, evaluation inputs and generated reports are maintained separately from this source repository. Use the [API contract](docs/API_CONTRACT.md) for the application interfaces.

## Checks

```sh
python -m pytest nanopore_pipeline/tests
cd frontend
npm test
```
