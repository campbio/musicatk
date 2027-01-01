# Publish the pkgdown site from a gh-pages branch

## Why

camplab.net serves two different things under `/musicatk/`:

- `/musicatk/` itself is a hand-built landing page, not pkgdown output,
  with its own `css/` and `img/`. It has a button to the documentation
  (`camplab.net/musicatk/current/index.html`) and the only link anywhere
  to the hosted Shiny app, `https://musicatk.bu.edu/`; the repository
  does not mention that address.
- `/musicatk/current/` is the pkgdown site, published by copying the
  committed `docs/` there by hand.

The copying stopped: on 2027-01-01 `current/index.html` answered with
`last-modified: Sat, 18 Jan 2025`, while `docs/` in the repository was
last rebuilt on 2026-12-28 (8b46f26). Everything since January 2025,
the MOTIVE and MOTET articles included, has never reached a reader. The
vignette's links to those two articles (added in 2.7.46) point at
`www.camplab.net/musicatk/articles/...`, a path that never existed, so
they answer 404 today.

Moving to a `gh-pages` branch makes publishing one command
(`make site-deploy`) with no second copy to keep in step, and takes the
86 MB of generated `docs/` out of the repository's future diffs.

## The constraint that shapes this

GitHub Pages serves a whole hostname; it cannot be mounted at a path of
another site. `camplab.net/musicatk/current` can therefore never *be*
the Pages site. The maintainer's decisions (2027-01-01):

- the site's own address is `https://campbio.github.io/musicatk`, the
  plain project-pages URL, and that becomes the package's canonical URL;
- the old documentation paths on camplab.net redirect there. camplab.net
  is behind Cloudflare (104.21.12.225 / 172.67.196.130,
  `server: cloudflare`), so the redirect is a Cloudflare rule, which the
  maintainer writes;
- the landing page at `camplab.net/musicatk/` stays, because it is the
  only way in to `musicatk.bu.edu`. Its documentation button is pointed
  at the new address, and no redirect catches it;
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
  opening paragraph and the MOTIVE and MOTET ones added in 2.7.46, which
  answer 404 today (see Why). They have to stay absolute, since on
  Bioconductor the vignette is not part of the pkgdown site.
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
   files whose names begin with an underscore. **Done 2027-01-01**: the
   branch holds only `.nojekyll`.

   ```
   git worktree add --orphan -b gh-pages ../musicatk-ghpages
   cd ../musicatk-ghpages
   touch .nojekyll
   git add .nojekyll
   git commit -m "Initialise the gh-pages branch"
   git push campbio gh-pages
   cd -
   git worktree remove ../musicatk-ghpages
   ```

   `worktree add --orphan` (git 2.42 or later) starts the worktree empty.
   The older recipe, `checkout --orphan` then `git reset` in a detached
   worktree, leaves every file of the package there untracked, so the
   final `worktree remove` refuses without `--force`.

   `usethis::use_github_pages()` does the same thing and turns Pages on,
   but it defaults to the `origin` remote; this repository deploys to
   `campbio`, so the commands above are the safer route.
2. Settings -> Pages -> source `gh-pages`, root. **Done 2027-01-01**:
   GitHub reports the site at `https://campbio.github.io/musicatk/`, with
   no custom domain.
3. Merge stage 1, then `make site-deploy`. No Makefile change is needed:
   the `NEED_GH_PAGES` guard only blocks the first deploy, and passes
   once the branch exists. `HIDE_AGENT_MDS` keeps `AGENTS.md` and
   `CLAUDE.md` out of the build, which matters because pkgdown renders
   root Markdown into the site: `docs/CONTRIBUTING.html` and
   `docs/SECURITY.html` are there from earlier builds.
4. Check `https://campbio.github.io/musicatk/`, in particular that the
   MOTET article and its figures are there.
5. Only then the Cloudflare redirects, so they never point at an empty
   site. Path-preserving 301s that keep the query string, each matching
   **both** hostnames: old links use `www.camplab.net` (the old
   `DESCRIPTION`, `_pkgdown.yml` and vignette) and `camplab.net` (the
   Shiny app and the landing page's button). A wildcard host such as
   `*camplab.net` covers both.

   - `/musicatk/current/*` to `https://campbio.github.io/musicatk/${n}`,
     where `${n}` is the wildcard after `current/`. The old site kept
     its build here and links into it are still in use: the Shiny app's
     two help links (`inst/shiny/ui.R:62` and
     `inst/shiny/ui_import.R:87`) and the landing page's button;
   - `/musicatk/articles/*` to
     `https://campbio.github.io/musicatk/articles/${n}`, so the MOTIVE and
     MOTET links in the vignettes already built for 2.7.46 and 2.7.47
     land on the articles instead of a 404.

   No rule for `/musicatk/` itself or anything else under it: that is
   the landing page and its `css/` and `img/`, which stay. A catch-all
   `/musicatk/*` rule would send the landing page to the pkgdown home
   and lose the only link to `musicatk.bu.edu`.

   The Shiny links are left as they are in stage 1 on purpose. The lint
   job lints every changed R file as a whole and fails on any lint, and
   those two files carry 22 and 46 lints from the backlog, so a
   two-character URL edit would turn it red. They are safe behind the
   `current/` rule, and belong in whatever PR cleans those files.
6. On the camplab.net origin, point the landing page's documentation
   button at `https://campbio.github.io/musicatk/`, so it no longer goes
   through the redirect.
7. If anything on the origin still copies `docs/` into `current/`, turn
   it off once the redirect is in. Otherwise a reader who reaches the
   origin directly keeps getting the January 2025 copy.
8. Check the redirects from both hostnames, for example with
   `curl -sI https://www.camplab.net/musicatk/current/articles/tutorial_tcga_ui.html`
   and the same with `camplab.net`, and that `camplab.net/musicatk/`
   still shows the landing page.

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
- The hosted app `musicatk.bu.edu` is reachable only through the
  camplab.net landing page. If that page is ever retired, link the app
  from the pkgdown site (the navbar or the README) first.
- `gh-pages` must never reach the Bioconductor remote. Nothing pushes it
  there: `sync-stable.yaml` only acts on `RELEASE_*`, `main` and
  `master`, and `make site-deploy` pushes to `campbio`.
