# Tiny helpers for xie
PY ?= python3
PKG ?= xie
V ?= 1.0.0

.PHONY: help tag build install wheel-install clean release version

help:
	@echo "Targets:"
	@echo "  make tag V=1.0.1        # create annotated tag v<V>"
	@echo "  make build              # build sdist + wheel"
	@echo "  make install            # editable install (pip install -e .)"
	@echo "  make wheel-install V=.. # install built wheel for version V"
	@echo "  make version            # run 'xie -V'"
	@echo "  make release V=..       # push code + tag v<V>"
	@echo "  make clean              # remove build artifacts"

tag:
	git tag -a v$(V) -m "$(PKG) $(V)"

build:
	$(PY) -m build

install:
	pip install -e .

wheel-install:
	pip install dist/$(PKG)-$(V)-py3-none-any.whl

version:
	xie -V

release:
	git push -u origin main
	git push origin v$(V)

clean:
	rm -rf build dist *.egg-info

