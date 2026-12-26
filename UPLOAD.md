# Uploading this repository to GitHub

The `GitHub_upload/` folder is the repository root: commit its contents
directly (do not commit the parent folder or `GitHub_upload.zip`).

```sh
cd GitHub_upload
git init
git add .
git commit -m "Add numerical experiment code: Section 5, Appendix A, Section 4.7"
git branch -M main
git remote add origin https://github.com/<your-account>/<your-repo>.git
git push -u origin main
```

Alternatively, create an empty repository on GitHub and drag the contents
of `GitHub_upload/` into the web upload page; `GitHub_upload.zip` is a
convenience archive of the same content.

## Checks before pushing

- 69 files, about 9.4 MB total; the largest file is 4.6 MB
  (`fixture.mat`), far below GitHub's 100 MB per-file limit.
- `.gitignore` excludes `.DS_Store`, MATLAB autosaves (`.asv`), `.fig`
  scratch figures and Python caches.
- No credentials or personal data are included. The only absolute user
  path is a commented-out example in `gncw1.m`; `camera1.m` resolves the
  image through `$HOME/Desktop/Diff_gear-grayscale.jpg`.
- `requirements.txt` lists the Python dependencies for the verification
  scripts in block 3.
