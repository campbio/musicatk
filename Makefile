# Makefile for an r-bioc-dev-standards package. Run `make help` to list
# targets. Recipe lines must start with a tab.
#
# The standard targets (test, check, bioccheck, ...) live in the shared
# standards.mk in r-bioc-dev-standards, not here. It's downloaded to a cache
# on first use and refreshed at every Claude session start.

# Package settings. Uncomment to change a default (see standards.mk).
# FORCE_SUGGESTS = FALSE

# Extra targets that only people may run (list them in AGENTS.md too), e.g.
# PEOPLE_ONLY := clean site-deploy
PEOPLE_ONLY := style site site-deploy clean

# Guards. Settings allow `make test-one` with any arguments, so this file
# checks them itself, before anything else runs:
# - FILTER may contain only letters, digits, '.', '_' and '-' (checked on
#   its raw value, before make expands it);
# - no other variable may be set on the command line, since one could
#   change which makefile, shell, or source is used (environment variables
#   still work, e.g. R_BIOC_STANDARDS_REF=<branch> make help);
# - test-one and article must be the only target;
# - PEOPLE_ONLY targets refuse to run from Claude Code, which sets
#   CLAUDECODE in its shell (settings deny rules match only exact commands).
_ok_chars := a b c d e f g h i j k l m n o p q r s t u v w x y z \
  A B C D E F G H I J K L M N O P Q R S T U V W X Y Z 0 1 2 3 4 5 6 7 8 9 . _ -
_strip_ok = $(if $(2),$(call _strip_ok,$(subst $(firstword $(2)),,$(1)),$(wordlist 2,$(words $(2)),$(2))),$(1))
_filter_error := FILTER may contain only letters, digits, '.', '_' and '-'
ifneq ($(findstring $$,$(value FILTER)),)
  $(error $(_filter_error))
endif
ifneq ($(words $(value FILTER)),$(if $(value FILTER),1,0))
  $(error $(_filter_error))
endif
ifneq ($(call _strip_ok,$(value FILTER),$(_ok_chars)),)
  $(error $(_filter_error))
endif
_cmdline_vars := $(filter-out FILTER,$(foreach v,$(.VARIABLES),$(if $(filter command line,$(origin $(v))),$(v))))
ifneq ($(_cmdline_vars),)
  $(error Only FILTER=<pattern> may be set on the make command line (found: $(_cmdline_vars)); set other variables in the environment or above)
endif
ifneq ($(filter test-one article,$(MAKECMDGOALS)),)
  ifneq ($(words $(MAKECMDGOALS)),1)
    $(error make $(firstword $(filter test-one article,$(MAKECMDGOALS))) must be run on its own)
  endif
endif
ifneq ($(CLAUDECODE),)
  ifneq ($(filter $(PEOPLE_ONLY),$(MAKECMDGOALS)),)
    $(error $(filter $(PEOPLE_ONLY),$(MAKECMDGOALS)) is for people only; ask the developer to run it)
  endif
endif

R_BIOC_STANDARDS_REF ?= v1
R_BIOC_STANDARDS_BASE ?= https://raw.githubusercontent.com/campbio/r-bioc-dev-standards/$(R_BIOC_STANDARDS_REF)
STANDARDS_MK := $(or $(XDG_CACHE_HOME),$(HOME)/.cache)/r-bioc-dev-standards/$(R_BIOC_STANDARDS_REF)/standards.mk

include $(STANDARDS_MK)

$(STANDARDS_MK):
	@mkdir -p "$(@D)"
	curl -fsSL --max-time 30 "$(R_BIOC_STANDARDS_BASE)/shared/standards.mk" -o "$@.tmp"
	@mv -f "$@.tmp" "$@"

# Extra targets for this package go below, each listed in AGENTS.md. To
# replace a standard target, define it here; make warns that it overrides
# the shared recipe.

.PHONY: build style site site-deploy app test-app clean

build:  ## Build the source tarball in the repo root
	R CMD build .

style:  ## Apply styler to the whole package (people only; not in CI)
	Rscript -e 'styler::style_pkg()'

# pkgdown turns every top-level .md file into a site page and has no setting
# to skip one. The agent instruction files aren't documentation, so the site
# targets move them to a temporary folder while pkgdown runs and put them
# back when the shell exits, whether the build succeeds, fails or is
# interrupted (#255). Deleting the pages afterwards would leave them in
# sitemap.xml and search.json. Use as a prefix: `$(HIDE_AGENT_MDS) <command>`.
#
# deploy_to_branch() creates gh-pages when the remote lacks it, and checks
# the current branch out again afterwards, which brings the hidden files
# back before the build. NEED_GH_PAGES stops site-deploy until the branch
# exists.
AGENT_MDS := AGENTS.md CLAUDE.md GEMINI.md
HIDE_AGENT_MDS = aside=$$(mktemp -d) && \
  restore() { \
    for f in $(AGENT_MDS); do \
      if [ ! -e "$$aside/$$f" ]; then continue; fi; \
      if [ -e "$$f" ]; then echo "$$f exists; left the original in $$aside" >&2; \
      else mv "$$aside/$$f" "$$f"; fi; \
    done; \
    rmdir "$$aside" 2>/dev/null || true; \
  } && \
  trap restore EXIT && trap 'exit 129' HUP && trap 'exit 130' INT && trap 'exit 143' TERM && \
  for f in $(AGENT_MDS); do if [ -e "$$f" ]; then mv "$$f" "$$aside/"; fi; done && \
  echo "Moved the agent instruction files to $$aside until the build ends" &&
NEED_GH_PAGES = remote=$${PKGDOWN_REMOTE:-campbio} && \
  if ! git ls-remote --exit-code --heads "$$remote" gh-pages >/dev/null; then \
    echo "$$remote has no gh-pages branch. Create it before the first deploy: deploy_to_branch() would otherwise check the agent instruction files back out while it creates the branch, and publish them." >&2; \
    exit 1; \
  fi &&

site:  ## Full local pkgdown build (people only; slow)
	@$(HIDE_AGENT_MDS) Rscript -e 'pkgdown::build_site()'

site-deploy:  ## Build and push the site to gh-pages on campbio (PKGDOWN_REMOTE overrides; people only)
	@$(NEED_GH_PAGES) $(HIDE_AGENT_MDS) Rscript -e 'pkgdown::deploy_to_branch(remote = Sys.getenv("PKGDOWN_REMOTE", "campbio"))'

app:  ## Launch the Shiny app for visual verification
	Rscript -e 'shiny::runApp(system.file("shiny", package = "musicatk"))'

test-app:  ## shinytest2 smoke suite (placeholder until tests/app/ exists)
	@if [ -d tests/app ]; then \
		Rscript -e 'testthat::test_dir("tests/app")'; \
		else \
		echo "tests/app/ not present yet; see AGENTS.md (Tests)."; \
		fi

clean:  ## Remove build artifacts (people only)
	rm -f musicatk_*.tar.gz
	rm -rf musicatk.Rcheck
