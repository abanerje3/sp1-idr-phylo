CONFIG ?= config/sp1.yaml
DEVICE ?= cpu

# Stages 1-6 are the core pipeline. 7-9 are opt-in: 7 needs a 5.4 GB model,
# 8 and 9 need the network on first run.
all: orthologs align tree rates comparative figures

# Everything that runs from the committed inputs, with no network at all.
# This is what CI runs.
offline: align tree rates comparative figures

orthologs:   ; python src/s01_orthologs.py   --config $(CONFIG)
align:       ; python src/s02_align.py       --config $(CONFIG)
tree:        ; python src/s03_tree.py        --config $(CONFIG)
rates:       ; python src/s04_site_rates.py  --config $(CONFIG)
comparative: ; python src/s05_comparative.py --config $(CONFIG)
figures:     ; python src/s06_figures.py     --config $(CONFIG)

peint:          ; python src/s07_peint.py --config $(CONFIG) --device $(DEVICE)
peint-selftest: ; python src/s07_peint.py --config $(CONFIG) --device $(DEVICE) --selftest
structure:      ; python src/s08_structure.py --config $(CONFIG)
zf:             ; python src/s09_zf_contacts.py --config $(CONFIG)

provenance: ; python scripts/provenance.py --config $(CONFIG)
verify:     ; python scripts/verify.py

# Moves the reference outputs. Only after a change you have inspected.
reference: ; python scripts/make_reference.py

# Keeps the committed inputs; removes only what the pipeline regenerates.
clean:
	git clean -fX data results 2>/dev/null || true
	rm -f data/trimmed.fa data/full.aln.fa data/rates_input.fa \
	      data/regions.json data/sites.json data/rates.* data/tree.*
	rm -f results/*.csv results/*.png results/*.nwk results/provenance.json

.PHONY: all offline orthologs align tree rates comparative figures \
        peint peint-selftest structure zf provenance verify reference clean
