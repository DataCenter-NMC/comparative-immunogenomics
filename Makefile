SHELL := /bin/bash

# Configurable paths (portable by default; auto-detects Dartmouth scratch when present)
REPO_ROOT ?= $(CURDIR)
SCRATCH_ROOT ?= $(shell if [ -d "/dartfs-hpc/scratch/$$USER/comparative-immunogenomics" ]; then echo "/dartfs-hpc/scratch/$$USER/comparative-immunogenomics"; else echo "$(REPO_ROOT)/work"; fi)
ENV_PREFIX ?= $(SCRATCH_ROOT)/envs/comp-immuno
PY_UV_ENV ?= $(SCRATCH_ROOT)/envs/py-uv

PYTHON_BIN ?= $(if $(wildcard $(PY_UV_ENV)/bin/python),$(PY_UV_ENV)/bin/python,python3)
PYTEST_BIN ?= $(if $(wildcard $(PY_UV_ENV)/bin/pytest),$(PY_UV_ENV)/bin/pytest,pytest)
RSCRIPT_BIN ?= $(if $(wildcard $(ENV_PREFIX)/bin/Rscript),$(ENV_PREFIX)/bin/Rscript,Rscript)
QUARTO_BIN ?= $(if $(wildcard $(ENV_PREFIX)/bin/quarto),$(ENV_PREFIX)/bin/quarto,quarto)
R_LIBS_ENV := $(if $(wildcard $(ENV_PREFIX)/lib/R/library),R_LIBS_USER=$(ENV_PREFIX)/lib/R/library,)

.PHONY: help m0_env_download m0_uv_sync m0_verify m1 m2 m3 m4 m5 m6 test report clean_tmp \
        local_remediate local_figures local_reports

help:
	@echo "Comparative Immunogenomics Workflow Targets"
	@echo ""
	@echo "  Paths (override via CLI or environment):"
	@echo "    REPO_ROOT    = $(REPO_ROOT)"
	@echo "    SCRATCH_ROOT = $(SCRATCH_ROOT)"
	@echo ""
	@echo "  Portable Local / Generic HPC Targets:"
	@echo "    make local_remediate   - Run SDRF audit + M6 sensitivity/CAMERA/signature remediation locally"
	@echo "    make local_figures     - Regenerate redesigned main & supplementary figures locally"
	@echo "    make local_reports     - Render executive_brief & full report (HTML + PDF) locally"
	@echo "    make test              - Run pytest and testthat verification suites"
	@echo ""
	@echo "  Dartmouth Discovery Slurm Wrappers (discovery8 / standard partition):"
	@echo "    make m0_env_download   - Build R/Quarto Conda env & download approved datasets"
	@echo "    make m0_uv_sync        - Lock & sync Python uv environment on scratch"
	@echo "    make m0_verify         - Verify raw counts, RNA-only filter, lanes & cohorts"
	@echo "    make m1                - Whole-PBMC pseudobulk DE, singscore & common-universe fgsea"
	@echo "    make m2                - Single-cell harmonization, CLR composition & cell-type DE/fgsea"
	@echo "    make m3                - Bidirectional Seurat v5 mapping, UCell & MetaNeighbor"
	@echo "    make m4                - Cross-disease 4-way classification, LODO & sensitivities S1-S4"
	@echo "    make m6                - Post-primary remediation (CAMERA, SDRF, matched-stratum, Sanger, ARHGEF25, signatures)"
	@echo "    make m5                - Redesigned Figures 1-5 + supplementary + executive brief & full report"

# --- Portable Local / Generic Commands ---
local_remediate:
	REPO_ROOT=$(REPO_ROOT) SCRATCH_ROOT=$(SCRATCH_ROOT) $(PYTHON_BIN) python/m6_sdrf_audit.py
	REPO_ROOT=$(REPO_ROOT) SCRATCH_ROOT=$(SCRATCH_ROOT) $(R_LIBS_ENV) $(RSCRIPT_BIN) R/m6_remediation.R

local_figures:
	REPO_ROOT=$(REPO_ROOT) SCRATCH_ROOT=$(SCRATCH_ROOT) $(R_LIBS_ENV) $(RSCRIPT_BIN) R/m5_figures.R

local_reports:
	cd report && REPO_ROOT=$(REPO_ROOT) SCRATCH_ROOT=$(SCRATCH_ROOT) $(R_LIBS_ENV) $(QUARTO_BIN) render executive_brief.qmd --to html,pdf
	cd report && REPO_ROOT=$(REPO_ROOT) SCRATCH_ROOT=$(SCRATCH_ROOT) $(R_LIBS_ENV) $(QUARTO_BIN) render report.qmd --to html,pdf

test:
	@REPO_ROOT=$(REPO_ROOT) SCRATCH_ROOT=$(SCRATCH_ROOT) \
	XDG_CACHE_HOME=$(SCRATCH_ROOT)/cache/xdg \
	MPLCONFIGDIR=$(SCRATCH_ROOT)/cache/xdg/matplotlib \
	TMPDIR=$(SCRATCH_ROOT)/cache/tmp \
	PYTHONNOUSERSITE=1 $(PYTEST_BIN) -v tests/pytest && \
	REPO_ROOT=$(REPO_ROOT) SCRATCH_ROOT=$(SCRATCH_ROOT) \
	XDG_CACHE_HOME=$(SCRATCH_ROOT)/cache/xdg \
	TMPDIR=$(SCRATCH_ROOT)/cache/tmp \
	$(R_LIBS_ENV) $(RSCRIPT_BIN) -e "testthat::test_dir('tests/testthat', stop_on_failure = TRUE)"

# --- Dartmouth Discovery Slurm Wrappers ---
m0_env_download:
	REPO_ROOT=$(REPO_ROOT) SCRATCH_ROOT=$(SCRATCH_ROOT) sbatch slurm/m0_env_and_download.sbatch

m0_uv_sync:
	REPO_ROOT=$(REPO_ROOT) SCRATCH_ROOT=$(SCRATCH_ROOT) sbatch slurm/m0_uv_sync.sbatch

m0_verify:
	REPO_ROOT=$(REPO_ROOT) SCRATCH_ROOT=$(SCRATCH_ROOT) sbatch slurm/m0_verify.sbatch

m1:
	@jid_cov=$$(REPO_ROOT=$(REPO_ROOT) SCRATCH_ROOT=$(SCRATCH_ROOT) sbatch --parsable slurm/m1_covid.sbatch | cut -d';' -f1); \
	jid_ms=$$(REPO_ROOT=$(REPO_ROOT) SCRATCH_ROOT=$(SCRATCH_ROOT) sbatch --parsable slurm/m1_ms.sbatch | cut -d';' -f1); \
	echo "Submitted m1_covid=$${jid_cov}, m1_ms=$${jid_ms}"; \
	REPO_ROOT=$(REPO_ROOT) SCRATCH_ROOT=$(SCRATCH_ROOT) sbatch --dependency=afterok:$${jid_cov}:$${jid_ms} slurm/m1_pathway.sbatch

m2:
	@jid_cov=$$(REPO_ROOT=$(REPO_ROOT) SCRATCH_ROOT=$(SCRATCH_ROOT) sbatch --parsable slurm/m2_covid.sbatch | cut -d';' -f1); \
	jid_ms=$$(REPO_ROOT=$(REPO_ROOT) SCRATCH_ROOT=$(SCRATCH_ROOT) sbatch --parsable slurm/m2_ms.sbatch | cut -d';' -f1); \
	echo "Submitted m2_covid=$${jid_cov}, m2_ms=$${jid_ms}"; \
	REPO_ROOT=$(REPO_ROOT) SCRATCH_ROOT=$(SCRATCH_ROOT) sbatch --dependency=afterok:$${jid_cov}:$${jid_ms} slurm/m2_pathway.sbatch

m3:
	REPO_ROOT=$(REPO_ROOT) SCRATCH_ROOT=$(SCRATCH_ROOT) sbatch slurm/m3b_mapping.sbatch
	REPO_ROOT=$(REPO_ROOT) SCRATCH_ROOT=$(SCRATCH_ROOT) sbatch slurm/m3c_ucell.sbatch
	REPO_ROOT=$(REPO_ROOT) SCRATCH_ROOT=$(SCRATCH_ROOT) sbatch slurm/m3d_metaneighbor.sbatch

m4:
	REPO_ROOT=$(REPO_ROOT) SCRATCH_ROOT=$(SCRATCH_ROOT) sbatch slurm/m4_cross_sensitivity.sbatch

m6:
	REPO_ROOT=$(REPO_ROOT) SCRATCH_ROOT=$(SCRATCH_ROOT) sbatch slurm/m6_remediation.sbatch

m5:
	REPO_ROOT=$(REPO_ROOT) SCRATCH_ROOT=$(SCRATCH_ROOT) sbatch slurm/m5_figures_report.sbatch

report: m5

clean_tmp:
	rm -rf $(SCRATCH_ROOT)/cache/tmp/*

# ==============================================================================
# V2 Extension Targets (Preserving all V1 targets above untouched)
# ==============================================================================
V2_R_ENV ?= $(SCRATCH_ROOT)/envs/comp-immuno-v2
V2_CELLANOVA_ENV ?= $(SCRATCH_ROOT)/envs/py-cellanova
V2_RSCRIPT_BIN ?= $(if $(wildcard $(V2_R_ENV)/bin/Rscript),$(V2_R_ENV)/bin/Rscript,$(RSCRIPT_BIN))
V2_QUARTO_BIN ?= $(if $(wildcard $(V2_R_ENV)/bin/quarto),$(V2_R_ENV)/bin/quarto,$(QUARTO_BIN))
V2_R_LIBS_ENV := $(if $(wildcard $(V2_R_ENV)/lib/R/library),R_LIBS_USER=$(V2_R_ENV)/lib/R/library,$(R_LIBS_ENV))

.PHONY: v2_test v2_m0_envs v2_m0_download_audit v2_m0 v2_m1 v2_m2 v2_m3 v2_m4 v2_m5 v2_m6 v2_m7 v2_m8 v2_local_figures v2_local_reports

v2_test:
	@REPO_ROOT=$(REPO_ROOT) SCRATCH_ROOT=$(SCRATCH_ROOT) \
	XDG_CACHE_HOME=$(SCRATCH_ROOT)/cache/xdg \
	MPLCONFIGDIR=$(SCRATCH_ROOT)/cache/xdg/matplotlib \
	TMPDIR=$(SCRATCH_ROOT)/cache/tmp \
	PYTHONNOUSERSITE=1 $(PYTEST_BIN) -v tests/v2_pytest && \
	REPO_ROOT=$(REPO_ROOT) SCRATCH_ROOT=$(SCRATCH_ROOT) \
	XDG_CACHE_HOME=$(SCRATCH_ROOT)/cache/xdg \
	TMPDIR=$(SCRATCH_ROOT)/cache/tmp \
	$(V2_R_LIBS_ENV) $(V2_RSCRIPT_BIN) -e "testthat::test_dir('tests/v2_testthat', stop_on_failure = TRUE)"

v2_m0_envs:
	REPO_ROOT=$(REPO_ROOT) SCRATCH_ROOT=$(SCRATCH_ROOT) sbatch slurm/v2_m0_envs.sbatch

v2_m0_download_audit:
	REPO_ROOT=$(REPO_ROOT) SCRATCH_ROOT=$(SCRATCH_ROOT) sbatch slurm/v2_m0_download_audit.sbatch

v2_m0: v2_m0_envs v2_m0_download_audit

v2_m1:
	REPO_ROOT=$(REPO_ROOT) SCRATCH_ROOT=$(SCRATCH_ROOT) sbatch slurm/v2_m1_gse137143.sbatch

v2_m2:
	REPO_ROOT=$(REPO_ROOT) SCRATCH_ROOT=$(SCRATCH_ROOT) sbatch slurm/v2_m2_ms_fine.sbatch

v2_m3:
	REPO_ROOT=$(REPO_ROOT) SCRATCH_ROOT=$(SCRATCH_ROOT) sbatch slurm/v2_m3_cellanova.sbatch

v2_m4:
	REPO_ROOT=$(REPO_ROOT) SCRATCH_ROOT=$(SCRATCH_ROOT) sbatch slurm/v2_m4_gsva.sbatch

v2_m5:
	REPO_ROOT=$(REPO_ROOT) SCRATCH_ROOT=$(SCRATCH_ROOT) sbatch slurm/v2_m5_decoupler.sbatch

v2_m6:
	REPO_ROOT=$(REPO_ROOT) SCRATCH_ROOT=$(SCRATCH_ROOT) sbatch slurm/v2_m6_replication.sbatch

v2_m7:
	REPO_ROOT=$(REPO_ROOT) SCRATCH_ROOT=$(SCRATCH_ROOT) sbatch slurm/v2_m7_figures_report.sbatch

v2_m8: v2_m7

v2_local_figures:
	REPO_ROOT=$(REPO_ROOT) SCRATCH_ROOT=$(SCRATCH_ROOT) $(V2_R_LIBS_ENV) $(V2_RSCRIPT_BIN) R/v2_m7_figures.R

v2_local_reports:
	cd report && REPO_ROOT=$(REPO_ROOT) SCRATCH_ROOT=$(SCRATCH_ROOT) $(V2_R_LIBS_ENV) $(V2_QUARTO_BIN) render v2_executive_brief.qmd --to html,pdf
	cd report && REPO_ROOT=$(REPO_ROOT) SCRATCH_ROOT=$(SCRATCH_ROOT) $(V2_R_LIBS_ENV) $(V2_QUARTO_BIN) render v2_report.qmd --to html,pdf

