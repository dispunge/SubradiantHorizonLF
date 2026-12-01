PYTHON := $(shell if [ -x .venv/bin/python ]; then echo .venv/bin/python; else echo python3; fi)
LAKE := $(shell export PATH="$$HOME/.elan/bin:$$PATH"; command -v lake 2>/dev/null || echo lake)

.PHONY: all setup verify lean lean-cache figures manuscript audit clean

all: verify lean manuscript

setup:
	@if [ ! -d ".venv" ]; then echo "Creating Python virtual environment (.venv)..."; python3 -m venv .venv; fi
	.venv/bin/python -m pip install -r requirements.txt

verify:
	$(PYTHON) lf_horizon_subradiance.py
	$(PYTHON) lf_waveguide_analog.py
	$(PYTHON) checks/lf_rindler_overlap.py quick
	$(PYTHON) checks/lf_optical_geometry_check.py quick
	$(PYTHON) checks/lf_t1_check.py
	$(PYTHON) checks/lf_cut_exact_check.py
	$(PYTHON) checks/lf_printed_algebra_check.py
	$(PYTHON) checks/lf_manuscript_text_check.py
	$(PYTHON) checks/lf_subradiant_checks.py B C E F

lean-cache:
	cd lean && $(LAKE) exe cache get

lean:
	cd lean && $(LAKE) build
	$(PYTHON) scripts/audit_repo.py

figures:
	$(MAKE) -C manuscript figures

manuscript:
	$(MAKE) -C manuscript rebuild

audit: lean
	$(MAKE) -C manuscript audit

clean:
	$(MAKE) -C manuscript clean
	rm -f lf_horizon_subradiance.json lf_horizon_subradiance.pdf lf_horizon_subradiance.png
	rm -f lf_waveguide_analog.json lf_waveguide_analog.pdf lf_waveguide_analog.png
	rm -f fig1_horizon_inversion.pdf fig1_horizon_inversion.png fig2_waveguide_phase_diagram.pdf fig2_waveguide_phase_diagram.png
