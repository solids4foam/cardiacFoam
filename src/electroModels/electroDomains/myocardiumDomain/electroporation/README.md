# electroporation

Under a defibrillation shock the transmembrane potential next to an electrode reaches
volts. Real membrane does not follow: above a few hundred millivolts it opens aqueous
pores, which conduct in both directions and hold `Vm` down. Ionic models are written for
the physiological range and have no such pathway, so without it `Vm` keeps charging. This
class adds the pore current of DeBruin and Krassowska to the myocardium, for any ionic
model, in the monodomain and the bidomain. The defaults are their cardiac values, fitted
to shocks in guinea pig papillary muscle and used in bidomain tissue by Ashihara and
Trayanova (2004).

## Model

Pore density `N` (pores/m²), one state per cell:

    dN/dt = alpha exp((Vm/Vep)^2) (1 - (N/N0) exp(-q (Vm/Vep)^2))

Current density (A/m², outward positive), with `v = Vm F/(R T)`:

    Iep = N i_pore(Vm)
    i_pore = (pi rp^2 sigma / h) Vm (exp(v) - 1)
             / ( g(n v) exp(v) - g(-n v) ),   g(x) = (w0 exp(w0 - x) - x)/(w0 - x)

With `currentFreeVm` > 0 only `N - N_eq(currentFreeVm)` (and not less than zero) carries
current, `N_eq(V) = N0 exp(q (V/Vep)^2)` being the equilibrium density. In healthy tissue
`N` stays below `N_eq(0.1 V)`, so with `currentFreeVm 0.1` the current is zero there; under
a shock `N` grows by orders of magnitude and the subtraction is immaterial. Without it the
resting pores leak about 1.5 uA/cm2, which depolarises ventricular models with a small
resting conductance (ten Tusscher: about 8 mV).

`N` is advanced exactly over a step with `Vm` at the start of the step. Beyond
`|Vm|` of about 2 V the density would overflow `exp`; there `(Vm/Vep)^2` is capped at
`700/q`, by which point the pore current already dominates `Vm`. `Iep` reverses at
`Vm = 0`, so it enters the `Vm` equation as the implicit coefficient `chi Iep/Vm`
(`implicitSourceCoeff`), which keeps it stable at tissue time steps. A cell without a
`poreDensity` value starts from the equilibrium of its `Vm`.

## Use

In the myocardium solver coefficients (`monodomainSolverCoeffs` or `bidomainSolverCoeffs`):

    electroporation
    {
        // defaults; any entry can be overridden
        alpha               2e9;      // 1/(m^2 s)
        Vep                 0.126491; // V, 1/sqrt(b) with b = 6.25e-5 1/mV^2
        N0                  1.5e9;    // 1/m^2
        q                   2.46;
        poreRadius          2.5e-9;   // m, h/2: prefactor pi h sigma/4
        poreConductivity    1.3;      // S/m
        membraneThickness   5e-9;     // m
        w0                  5.25;
        n                   0.15;
        temperature         310;      // K
        currentFreeVm       0;        // V; 0.1 for no current in healthy tissue
    }

Without the sub-dictionary nothing changes. `poreDensity` is written with the other fields
and read on restart.

## Reference

K.A. DeBruin, W. Krassowska, Electroporation and shock-induced transmembrane potential in a
cardiac fiber during defibrillation strength shocks. Ann Biomed Eng 26 (1998) 584–596.

T. Ashihara, N.A. Trayanova, Asymmetry in membrane responses to electric shocks: insights
from bidomain simulations. Biophys J 87 (2004) 2271–2282.
doi:[10.1529/biophysj.104.043091](https://doi.org/10.1529/biophysj.104.043091)
