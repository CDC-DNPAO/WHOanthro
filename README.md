# WHOanthro (discontinued) <img src="man/figures/logo.png" align="right" height="139" alt="whoanthro logo" />

**This package is no longer maintained.** Use `who_z()` in
[cdcanthro](https://CRAN.R-project.org/package=cdcanthro), which calculates
z-scores based on the WHO Child Growth Standards.

```r
install.packages("cdcanthro")
```

## Switching from `whoanthro()` to `who_z()`

```r
library(cdcanthro)

# old
# out <- whoanthro(d, agedays = agedays, wt = wt, lenhei = lenhei, headc = headc)

# new
out <- who_z(d, agedays = agedays, wt = wt, lenhei = lenhei, headc = headc)
```

The units are unchanged: age in days, weight in kg, length/height and head
circumference in cm.

### Changes that can affect your code or results

| | `whoanthro()` | `who_z()` |
|:--|:--|:--|
| z-score names | `waz`, `lhaz`, `wflz`, `bmiz`, `headcz` | `who_waz`, `who_lhaz`, `who_wflz`, `who_bmiz`, `who_headcz` |
| Flag names | `fwaz`, `flhaz`, `fwflz`, `fbmiz`, `fheadcz` | unchanged |
| Upper age limit | 1856 days | 1826 days; older children get `NA` |
| Missing values in a supplied BMI column | left missing | calculated from weight and length/height |
| Text sex codes | matched on the first letter | matched on the whole word (e.g. `m`, `male`, `boy`); others give `NA` and a warning |
| Measurements <= 0 | used as given | set to `NA` |
| Measurement not available | could be given as `NA` | omit the argument |

The WHO reference tables were also rebuilt from the current WHO files, so
z-scores may differ very slightly from earlier results.

See `?who_z` for all arguments and outputs.

## Questions and bug reports

Please use the
[cdcanthro issue tracker](https://github.com/CDC-DNPAO/cdcanthro/issues).
