SHELL := /bin/bash
REPO_ROOT := /dartfs-hpc/rc/home/c/f008hzc/projects/comparative-immunogenomics
SCRATCH_ROOT := /dartfs-hpc/scratch/f008hzc/comparative-immunogenomics
ENV_PREFIX := $(SCRATCH_ROOT)/envs/comp-immuno

.PHONY: help m0_env_download m0_verify m1 m2 m3 m4 m5 test report clean_tmp

help:
	@echo "Comparative Immunogenomics Workflow Targets:"
	@echo "  make m0_env_download  - Submit Slurm job to build env & download datasets"
	@echo "  make m0_verify        - Submit Slurm job to verify counts & cohort metadata"
	@echo "  make m1               - Submit M1 parallel DE jobs + common-universe fgsea barrier"
	@echo "  make m2               - Submit M2 parallel cell-type DE jobs + pathway barrier"
	@echo "  make m3               - Submit M3B (Seurat v5), M3C (UCell), M3D (MetaNeighbor)"
	@echo "  make m4               - Submit M4 cross-disease comparison, LODO & sensitivities"
	@echo "  make m5               - Submit M5 Figures 1-5 + Quarto HTML/PDF report"
	@echo "  make test             - Run pytest and testthat verification suites"

m0_env_download:
	sbatch slurm/m0_env_and_download.sbatch

m0_verify:
	sbatch slurm/m0_verify.sbatch

m1:
	@jid_cov=$$(sbatch --parsable slurm/m1_covid.sbatch); \
	jid_ms=$$(sbatch --parsable slurm/m1_ms.sbatch); \
	echo "Submitted m1_covid=$${jid_cov}, m1_ms=$${jid_ms}"; \
	sbatch --dependency=afterok:$${jid_cov}:$${jid_ms} slurm/m1_pathway.sbatch

m2:
	@jid_cov=$$(sbatch --parsable slurm/m2_covid.sbatch); \
	jid_ms=$$(sbatch --parsable slurm/m2_ms.sbatch); \
	echo "Submitted m2_covid=$${jid_cov}, m2_ms=$${jid_ms}"; \
	sbatch --dependency=afterok:$${jid_cov}:$${jid_ms} slurm/m2_pathway.sbatch

m3:
	sbatch slurm/m3b_mapping.sbatch
	sbatch slurm/m3c_ucell.sbatch
	sbatch slurm/m3d_metaneighbor.sbatch

m4:
	sbatch slurm/m4_cross_sensitivity.sbatch

m5:
	sbatch slurm/m5_figures_report.sbatch

report: m5

test:
	@source /optnfs/common/miniconda3/etc/profile.d/conda.sh && \
	conda activate $(ENV_PREFIX) && \
	PYTHONNOUSERSITE=1 pytest -v tests/pytest && \
	R_LIBS_USER=$(ENV_PREFIX)/lib/R/library Rscript -e "testthat::test_dir('tests/testthat', stop_on_failure = TRUE)"

clean_tmp:
	rm -rf $(SCRATCH_ROOT)/cache/tmp/*
