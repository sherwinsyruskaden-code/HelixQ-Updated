# 0005. Configuration: strict pydantic models over layered YAML

* Status: accepted (Phase 0)
* Decision: configuration is YAML validated by frozen pydantic v2 models with `extra="forbid"`.
  A file may `extends` another file (recursive mapping merge, cycle detection). Dotted
  `key=value` overrides are applied after layering. `config_hash` is the SHA-256 of the canonical
  JSON of the validated config, independent of key order and formatting, and is recorded with
  every run.
* Why: a mistyped key must fail loudly instead of silently running a different experiment, and
  every result must be traceable to the exact settings that produced it.
* Alternatives considered: Hydra (powerful but heavy, with implicit behaviour that is hard to
  audit); plain dictionaries (no validation); dataclasses (no built-in validation).
* Consequence: each phase adds its own strict section (data, split, features, model); the schema
  version (`config_version`) is bumped on breaking changes.
