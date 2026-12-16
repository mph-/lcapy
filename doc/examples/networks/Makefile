PYFILES = $(wildcard *.py)
PNGFILES = $(PYFILES:.py=.png)

all: $(PNGFILES)

%.png: %.py
	cd $(dir $@); ipython  $(notdir $<)

clean:
	-rm $(PNGFILES)
