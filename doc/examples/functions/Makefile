PYFILES = $(wildcard *.py)
PNGFILES = $(PYFILES:.py=.png)

all: $(PNGFILES)

%.png: %.py function.mplstyle
	ipython  $<

clean:
	-rm $(PNGFILES)
