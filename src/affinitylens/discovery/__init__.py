"""IMPLEMENTED (v3): target-to-candidates discovery pipeline.

Stages: verified target -> evidence from public activity data -> candidate generation ->
chemical validation and feasibility -> novelty -> affinity prediction with uncertainty ->
ranking with QUBO selection. Every stage reports what it did and what it could not do.
"""
