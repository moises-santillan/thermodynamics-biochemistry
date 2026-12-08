# Publishing the preprint and getting a DOI

A checklist for the author. It needs to be done once; after that, each new version is a GitHub release.

## 1. Create the repository

1. On GitHub, create a **public** repository named `thermodynamics-biochemistry` under `moises-santillan`. If you choose another name, replace it in `_quarto.yml` (`repo-url`, `site-url`), `CITATION.cff`, `.zenodo.json`, `README.md` and `index.qmd`.
2. Push the contents of this folder to the `main` branch. The `.gitignore` excludes `_book/`, the build files, the private `permissions/` folder and `BIBLIOGRAPHY-CHECKLIST.md`.
3. Run `quarto publish gh-pages` once locally to create the `gh-pages` branch. Then, in **Settings → Pages**, select the `gh-pages` branch. From then on, `.github/workflows/publish.yml` republishes the HTML book on every push to `main`.

## 2. Connect Zenodo (one time)

1. Log in at <https://zenodo.org> with your GitHub account, and link your ORCID in Zenodo's profile settings.
2. Under **Account → GitHub**, switch on the `thermodynamics-biochemistry` repository.

## 3. Make the first release

1. On GitHub, go to **Releases → Draft a new release**. Create the tag `v0.1`, give it the title "Preprint, version 0.1", and add a few lines on what it contains.
2. Publish the release. Within a few minutes, Zenodo archives it and creates two DOIs:
   - a **version DOI**, for v0.1 only;
   - a **concept DOI**, which always resolves to the latest version. Cite this one.
3. Zenodo takes the title, authors, ORCID, licence and keywords from `.zenodo.json`. Check the record and edit it on Zenodo if needed.

## 4. Add the DOI to the book

Replace `10.5281/zenodo.XXXXXXX` with the concept DOI and uncomment the lines in:

- `CITATION.cff` (the two `doi:` lines);
- `README.md` (the DOI badge);
- `index.qmd` (the "How to cite" section).

Commit, push and make release `v0.1.1`, so the archived version also shows its own DOI.

## 5. Later versions

For each new version:

1. Update the version number in `_quarto.yml` (subtitle and page footer), `CITATION.cff` (`version`, `date-released`, `edition`), `.zenodo.json` (`version`) and the preprint notice in `index.qmd`.
2. Make a GitHub release with a new tag, such as `v0.2`. Zenodo adds a new version under the same concept DOI.

## Before the first release

- **Licence.** The repository uses CC BY-NC-SA 4.0 for text and figures and MIT for code. Once a version is published under a Creative Commons licence, that grant cannot be withdrawn for that version. If you prefer another licence (for example CC BY 4.0, or CC BY-NC-ND 4.0), change it now in `LICENSE.md`, `CITATION.cff`, `.zenodo.json`, the footer in `_quarto.yml` and the licence paragraph in `index.qmd`.
- **Later publication.** If a commercial edition may follow, confirm with the prospective publisher that an open preprint with a DOI is acceptable.
- **Private material.** Check that nothing private is in the repository. The `permissions/` folder and `BIBLIOGRAPHY-CHECKLIST.md` are excluded on purpose; decide whether `computational/` should be public.
