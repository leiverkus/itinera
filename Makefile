# Itinera – maintainer tasks. The QGIS plugin is the repo root itself;
# `make zip` packages it for QGIS "Install from ZIP". See scripts/package-plugin.sh.
.DEFAULT_GOAL := help

.PHONY: help zip test test-qgis lint clean

help: ## Show this help
	@grep -hE '^[a-z-]+:.*##' $(MAKEFILE_LIST) | sed -E 's/:.*## / — /' | sort

zip: ## Build the QGIS plugin zip (itinera-<version>.zip) from HEAD
	scripts/package-plugin.sh

test: ## Run the GUI-free core test suite
	python -m pytest -q

test-qgis: ## Run the plugin tests in the QGIS LTR container (needs Docker)
	scripts/test-qgis.sh ltr

lint: ## Run flake8 as the CI does
	python -m flake8 .

clean: ## Remove built plugin zips
	rm -f itinera-*.zip
