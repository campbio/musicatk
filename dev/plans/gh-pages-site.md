# Publish the pkgdown site from a gh-pages branch

## Why

The site is published today by copying the committed `docs/` to the
camplab.net origin, by hand. That stopped happening: on 2027-01-01
`https://www.camplab.net/musicatk/` answered with
`last-modified: Sun, 26 Jan 2025`, while `docs/` in the repository was
last rebuilt on 2026-12-28 (8b46f26). Everything since January 2025,
the MOTIVE and MOTET articles included, has never reached a reader.

Moving to a `gh-pages` branch makes publishing one command
(`make site-deploy`) with no second copy to keep in step, and takes the
86 MB of generated `docs/` out of the repository's future diffs.

## The constraint that shapes this

GitHub Pages serves a whole hostname; it cannot be mounted at a path of
another site. `camplab.net/musicatk` can therefore never *be* the Pages
site. The maintainer's decision (2027-01-01):

- the site's own address is `https://campbio.github.io/musicatk`, the
  plain project-pages URL, and that becomes the package's canonical URL;
- `camplab.net/musicatk` redirects there. camplab.net is behind
  Cloudflare (104.21.12.225 / 172.67.196.130, `server: cloudflare`), so
  the redirect is a Cloudflare rule, which the maintainer writes;
- deploys stay a deliberate local action. The site build needs the full
  Bioconductor stack and runs the `motive()` and `motet()` reference
  examples, which fit Stan models, so CI keeps out of it. This matches
  the note at the top of `.github/workflows/pkgdown-check.yaml`.

## Staging

The maintainer asked for the URL change now and the removal of `docs/`
once the rest is standing, so this plan is two PRs.

### Stage 1, this PR: the URL

- `_pkgdown.yml`: `url:` becomes `https://campbio.github.io/musicatk`.
  The navbar's home icon currently repeats the absolute URL; it becomes
  the relative `index.html`, so it follows the site wherever it is
  served from and no longer has to be edited when the address changes.
- `DESCRIPTION`: `URL:` the same address. This is what the Bioconductor
  landing page shows.
- `README.md`: the tutorials link points at
  `camplab.net/musicatk/current/index.html`, a layout the site no longer
  has; it becomes the new address.
- `vignettes/musicatk.Rmd`: the three absolute links, the one in the
  opening paragraph and the MOTIVE and MOTET ones added in 2.7.46. They
  have to stay absolute, since on Bioconductor the vignette is not part
  of the pkgdown site.
- `AGENTS.md`: the **pkgdown** paragraph says the migration hasn't been
  done. It now says where the site is published from and that `docs/` is
  on its way out, and keeps the rules that matter: never hand-edit
  `docs/`, never run `pkgdown::clean_site()`, and leave `make site` and
  `make site-deploy` to people.
- `NEWS.md` and `DESCRIPTION`: 2.7.48, because the vignette changes.

Not in stage 1: `docs/` stays exactly as it is, still committed, still
stale. Nothing in stage 1 changes what the old server serves.

### Stage 2, a later PR, once the site is up and the redirect works

- `git rm -r docs`, a `.gitignore` entry so `make site` can still build
  there locally, and the `^docs$` line in `.Rbuildignore` kept.
- The **Known repo-hygiene issues** list in AGENTS.md loses the two
  entries that only exist inside `docs/`: the duplicate tree under
  `docs/articles/articles/` and the 48 macOS `" 2"` files. #318, the
  orphaned `musicatk_help.html` with 45 broken images, goes with them.
- The repository's pack stays 270 MB: history keeps the old copies. This
  stops the growth, it does not undo it.

## What only the maintainer can do, in order

1. Create the branch on `campbio`: an orphan with nothing in it but
   `.nojekyll`, so GitHub does not run Jekyll over the site and drop the
   files whose names begin with an underscore.

   ```
   git worktree add --detach ../musicatk-ghpages
   cd ../musicatk-ghpages
   git checkout --orphan gh-pages
   git reset
   touch .nojekyll
   git add .nojekyll
   git commit -m "Initialise the gh-pages branch"
   git push campbio gh-pages
   cd -
   git worktree remove ../musicatk-ghpages
   ```

   `usethis::use_github_pages()` does the same thing and turns Pages on,
   but it defaults to the `origin` remote; this repository deploys to
   `campbio`, so the commands above are the safer route.
2. Settings -> Pages -> source `gh-pages`, root.
3. Merge stage 1, then `make site-deploy`. No Makefile change is needed:
   the `NEED_GH_PAGES` guard only blocks the first deploy, and passes
   once the branch exists. `HIDE_AGENT_MDS` keeps `AGENTS.md` and
   `CLAUDE.md` out of the build, which matters because pkgdown renders
   root Markdown into the site: `docs/CONTRIBUTING.html` and
   `docs/SECURITY.html` are there from earlier builds.
4. Check `https://campbio.github.io/musicatk/`, in particular that the
   MOTET article and its figures are there.
5. Only then the Cloudflare redirect, so it never points at an empty
   site. Two path-preserving 301s:

   - `camplab.net/musicatk/current/(.*)` to
     `https://campbio.github.io/musicatk/$1`, **first**, because the old
     site kept the newest build under `current/` and links into it are
     still in use: the Shiny app's two help links
     (`inst/shiny/ui.R:62` and `inst/shiny/ui_import.R:87`) point there,
     and so does nothing else now that the README is updated;
   - `camplab.net/musicatk/(.*)` to
     `https://campbio.github.io/musicatk/$1`, for everything else,
     including the article links people already have.

   The Shiny links are left as they are in stage 1 on purpose. The lint
   job lints every changed R file as a whole and fails on any lint, and
   those two files carry 22 and 46 lints from the backlog, so a
   two-character URL edit would turn it red. They are safe behind the
   `current/` rule, and belong in whatever PR cleans those files.
6. If anything on the camplab.net origin still copies `docs/` into
   place, turn it off once the redirect is in. Otherwise a reader who
   reaches the origin directly keeps getting the January 2025 copy.

## Tests and checks

- No R code changes, so no new tests. `make lint` is not needed.
- `make check-full`: the vignette changes, so it is rebuilt here.
- `make site-check`: the reference index is untouched, but the
  `_pkgdown.yml` edit should not break it.
- `make bioccheck`, as the version changes.
- The URLs are checked by reading them: the site they name does not
  exist until the maintainer's step 3, so a link checker would fail on
  all of them until then. Step 4 is where they are really verified.

## Risks

- Between the merge of stage 1 and step 3, `DESCRIPTION` and the
  vignette name an address that answers 404. The window is as long as
  the maintainer leaves it, and nothing automated reads those URLs.
- Bioconductor's landing page picks up the new `URL:` at the next
  release, not immediately.
- `gh-pages` must never reach the Bioconductor remote. Nothing pushes it
  there: `sync-stable.yaml` only acts on `RELEASE_*`, `main` and
  `master`, and `make site-deploy` pushes to `campbio`.
