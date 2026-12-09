# PC-485 · What silver-film resistance noise establishes about thermally activated defects

We find an energy band whose share of the measured 20 Hz noise can be bounded independently of a fitted defect distribution, within explicit physical and measurement tolerances. Two fits to the same silver-film data show how much microscopic ambiguity survives inside that band. A temperature-step covariance would access the missing pairing of relaxation times. [Results and derivations](proof.md) · [Audit](audit.md) · [Physics Commons problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-485)

## Reproduction

Run in this directory with Python 3. The first command uses the standard library and takes a few seconds. The remaining commands additionally require NumPy and SciPy.

    python3 -I -B verify.py
    python3 -B independent.py
    python3 -B silver.py
    python3 -B bounds.py

The [archived check](check_output.txt) re-evaluates the [exported ensembles](ensembles.csv) directly in ordinary Lorentzian form and verifies the continuous barrier bound. The [independent calculation](independent_output.txt) uses Markov matrix exponentials and recovers a known joint measure by two Hankel matrix pencils. The [fits and bandwidth sensitivity](silver_output.txt) can be recomputed from the [digitized measurements](silver.csv). Grid optimization proposes bounds. [The certificate](certify.py) verifies the displayed coefficients separately.

## Digitization

Use physical PDF page 46 (printed page 37), figure 2.3(a), of Adam Cole Weis's thesis. The source PDF SHA-256 is 8b0338a5c6807cd2aac49072b15fa5d0518f786a515fed9ee26058fd0edbb76c. The image was rasterized with PDFium at 2 pixels per PDF point to 1224×1584. The CSV gives open-circle centers in pixels measured from the top left. The power panel uses 85.5 pixels per decade with reference y=222. The common temperature axis uses x=316 at 100 K and x=589 at 600 K. The lower panel uses y=444 at exponent 1 with 255 pixels per exponent unit. Lower-panel half heights are approximate readings of the drawn error bars. Original graphics and the PDF remain with their publishers. [Figure source](https://dvh.physics.illinois.edu/theses/weis.pdf#page=46) · [Silver measurements](https://doi.org/10.1103/PhysRevLett.43.646)
