# 0004. No server infrastructure in the core

* Status: accepted (Phase 0)
* Decision: no database server, cache, authentication, message queue, microservices or
  container orchestration. Persistence is files (Parquet, JSON) plus a local MLflow store. The
  demo is Streamlit importing the inference module directly. FastAPI is added only if a second
  client appears and justifies a network boundary.
* Why: the project is a research benchmark. Accounts, roles and a database add no scientific
  value and were a large part of the earlier prototype's surface area.
* Alternatives considered: FastAPI from day one (a process boundary with no consumer);
  PostgreSQL for run metadata (MLflow already records runs).
