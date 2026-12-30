// The three implementations and the same run in each language. The homepage's
// "get started" section and /guide (Getting started) both use this.
// `version` comes from versions.json: on /dev the versions on main (written by
// scripts/sync_content.py), on / the released ones (written by scripts/build.mjs).
import versions from "./versions.json";

export const suite = [
  {
    name: "exubercore",
    lang: "C++ and Armadillo",
    status: "core" as const,
    version: versions.exubercore,
    description: "The recursive least-squares statistic, the replication loops of the Monte Carlo and bootstrap critical values (since 0.4.0), and the no-intercept statistic of the sign-based and time-transformed tests (since 0.5.0). It has no R or Python dependency: it takes plain matrices and returns statistics. Date-stamping and the other methods stay in the host language.",
    href: "https://github.com/kvasilopoulos/exubercore",
  },
  {
    name: "exuber",
    lang: "R, on CRAN",
    status: "stable" as const,
    version: versions.exuber,
    description: "The complete package: the statistic, Monte Carlo and wild-bootstrap critical values, date-stamping, plotting and panel methods.",
    install: 'install.packages("exuber")',
    href: "https://github.com/kvasilopoulos/exuber",
  },
  {
    name: "pyexuber",
    lang: "Python, via pybind11",
    status: "early" as const,
    version: versions.pyexuber,
    description: "Bindings to the same core, imported as exuber. The R functions are ported method by method (tests, bootstraps, dating, monitoring, multivariate methods, simulation and plotting) and cross-checked against R.",
    install: 'pip install "pyexuber[plot]"',
    href: "https://github.com/kvasilopoulos/pyexuber",
  },
];

export const examples = [
  {
    label: "R",
    lang: "r",
    code: `library(exuber)

# A simulated series of 120 observations with one bubble
y <- sim_psy1(n = 120, seed = 7)

rsim <- radf(y)                      # ADF, SADF, GSADF and the BSADF sequence
cv <- radf_mc_cv(n = 120, seed = 1)  # simulated 90, 95 and 99% critical values

summary(rsim, cv)                      # does each statistic beat its critical value?
autoplot(rsim, cv)                     # BSADF against its critical value over time
datestamp(rsim, cv, min_duration = 5)  # start and end of each explosive episode`,
  },
  {
    label: "Python",
    lang: "python",
    code: `import exuber
from exuber.sim import sim_psy1

# A simulated series of 120 observations with one bubble. numpy draws the
# shocks, so it is not the series of the R tab.
y = sim_psy1(n=120, seed=6)

rsim = exuber.radf(y)                  # RadfResult: .adf .sadf .gsadf .bsadf
cv = exuber.radf_mc_cv(n=120, seed=1)  # simulated 90, 95 and 99% critical values

exuber.summary(rsim, cv)                    # one table per series
exuber.autoplot(rsim, cv)                   # BSADF against its critical value
exuber.datestamp(rsim, cv, min_duration=5)  # episodes, as 0-based positions`,
  },
  {
    label: "C++",
    lang: "cpp",
    code: `#include <exubercore/radf.hpp>

arma::vec y = arma::cumsum(arma::randn(200));
auto result = exubercore::radf(y, /* min_win = */ 20);
// arma::vec: badf, then adf, sadf, gsadf, then the bsadf sequence.
// The reference entry gives the exact layout and offsets.`,
  },
];
