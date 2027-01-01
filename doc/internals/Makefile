all: circuits.pdf

FIGS = figs/TPA.pgf figs/TPB.pgf figs/TPG.pgf figs/TPH.pgf figs/TPY.pgf figs/TPZ.pgf figs/R-stamp.pgf figs/V-stamp.pgf figs/I-stamp.pgf figs/TFscs-stamp.pgf figs/TFscss-stamp.pgf figs/TFsscss-stamp.pgf figs/C-stamp.pgf figs/L-stamp.pgf

figs/%.pgf: ../examples/schematics/%.sch
	schtex $^ $@

figs:
	mkdir $@

circuits.pdf: circuits.tex figs $(FIGS)
	pdflatex circuits
	pdflatex circuits
