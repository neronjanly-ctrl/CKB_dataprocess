"""M8: Complete gcp_workloads Assembler & GCP TargetIntegrity Validator."""

from .workload_assembler import assemble_gcp_workloads, evaluate_workload_integrity

__all__ = ["assemble_gcp_workloads", "evaluate_workload_integrity"]
