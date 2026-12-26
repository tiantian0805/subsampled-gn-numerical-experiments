# Patch: gncw16.m on MATLAB R2022a

`gncw16.m` line 150 uses `XTickLabelInterpreter`, which is not an axes
property in MATLAB. On R2022a the script stops with "Unrecognized property
XTickLabelInterpreter for class Axes" at the timing bar chart. The valid
property is `TickLabelInterpreter` (available since R2016b).

Verified on 2026-12-27: after this one-line change, `gncw16.m` runs to
completion with scaled-down parameters. The uploaded `gncw16.m` is kept
verbatim as the original file; apply the patch if you want to rerun it:

```sh
patch -p1 < patches/gncw16_ticklabel_fix.patch
```
