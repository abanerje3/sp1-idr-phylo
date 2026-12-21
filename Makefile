CONFIG ?= config/sp1.yaml

all: orthologs align tree rates comparative figures

orthologs:   ; python src/s01_orthologs.py   --config $(CONFIG)
align:       ; python src/s02_align.py       --config $(CONFIG)
tree:        ; python src/s03_tree.py        --config $(CONFIG)
rates:       ; python src/s04_site_rates.py  --config $(CONFIG)
comparative: ; python src/s05_comparative.py --config $(CONFIG)
figures:     ; python src/s06_figures.py     --config $(CONFIG)

clean: ; rm -rf data/* results/* && touch data/.gitkeep results/.gitkeep
.PHONY: all orthologs align tree rates comparative figures clean
