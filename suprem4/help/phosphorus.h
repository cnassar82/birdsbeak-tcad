NAME
    phosphorus

SYNOPSIS
    Configure phosphorus diffusivity, clustering, segregation, activation kinetics, poly limits, and interface trapping.

PARAMETERS
    model              switch   (default=1)
        active dopant type
    donor              boolean  [model]
        Boolean option under `model`.
    acceptor           boolean  [model]
        Boolean option under `model`.
    implanted          boolean 
        selects implanted vs. grown-in diffusion coefficients
    grown.in           boolean 
        Boolean parameter `grown.in`.
    Dix.0              float    (default=3.85)
        Pre-exponential constant for Vo cm2/sec
    Dix.E              float    (default=3.66)
        Activation energy for Vo diffusivity - eV
    Dim.0              float    (default=4.44)
        Pre-exponential constant for V- cm2/sec
    Dim.E              float    (default=4.00)
        Activation energy for V- diffusivity - eV
    Dimm.0             float    (default=4.44)
        Pre-exponential constant for V- cm2/sec
    Dimm.E             float    (default=4.00)
        Activation energy for V- diffusivity - eV
    Dvx.0              float    (default=3.85)
        Pre-exponential constant for Vo cm2/sec
    Dvx.E              float    (default=3.66)
        Activation energy for Vo diffusivity - eV
    Dvm.0              float    (default=4.44)
        Pre-exponential constant for V- cm2/sec
    Dvm.E              float    (default=4.00)
        Activation energy for V- diffusivity - eV
    Dvmm.0             float    (default=4.44)
        Pre-exponential constant for V- cm2/sec
    Dvmm.E             float    (default=4.00)
        Activation energy for V- diffusivity - eV
    act.tau.0          float    [NEW]
        activation time constant prefactor, s (0 = instant)
    act.tau.E          float    [NEW]
        activation energy of the time constant, eV
    act.thresh         float    [NEW]
        concentration activated at once, cm-3
    spe.max            float    [NEW]
        active concentration left by solid-phase epitaxial regrowth of amorphous silicon (diffuse/sper.c)
    trap.max           float    [NEW]
        interface trap sites for phosphorus, cm-2 (0 = off)
    trap.ch.0          float    [NEW]
        half-filling phosphorus concentration prefactor, cm-3
    trap.ch.E          float    [NEW]
        half-filling concentration activation energy, eV
    trap.k             float    [NEW]
        trapping relaxation rate, 1/s (0 = local equilibrium)
    trap.h.0           float    [NEW]
        trapping transport coefficient prefactor, cm/s (Oh & Ward P: 0.715)
    trap.h.E           float    [NEW]
        trapping transport coefficient activation, eV (P: 1.75)
    trap.r.0           float    [NEW]
        detrap/trap ratio prefactor (P: 4e-3)
    trap.r.E           float    [NEW]
        detrap/trap ratio energy, eV, e/a = r.0 exp(+r.E/kT) (P: 0.37)
    trap.cmax.0        float    [NEW]
        solid solubility prefactor, cm-3
    trap.cmax.E        float    [NEW]
        solid solubility activation, eV
    trap.fi            float    [NEW]
        interstitial weighting of pair-driven trapping (five.stream, 0 = off)
    hcd.cref           float    [NEW]
        high-concentration diffusion reference electron density, cm-3 (0 = off)
    hcd.cpow           float    [NEW]
        high-concentration diffusion enhancement exponent
    pcl.ac             float    [NEW]
        P cluster capture radius, cm (0 = off)
    pcl.fac            float    [NEW]
        P cluster threshold C_enh / n_i (used when pcl.c0 = 0)
    pcl.c0             float    [NEW]
        P cluster threshold C_enh prefactor, cm-3 (0 = use pcl.fac x n_i)
    pcl.cE             float    [NEW]
        P cluster threshold C_enh activation energy, eV (Keys 2001: 0.9)
    pcl.tau.0          float    [NEW]
        P cluster dissolution time prefactor, s (0 = use phosphorus act.tau)
    pcl.tau.E          float    [NEW]
        P cluster dissolution activation energy, eV (default 4.0)
    pcl.n              float    [NEW]
        fixed interstitials bound per clustered P atom
    pcl.mmax           float    [NEW]
        max interstitials per clustered P, cl.mmax S/(S+pcl.sh) (0 = off)
    pcl.sh             float    [NEW]
        supersaturation I/I* at which P clusters are half filled
    pcl.kex            float    [NEW]
        exchange rate of P cluster interstitial content, 1/s (0 = local equilibrium)
    act.poly           float    [NEW]
        active limit in poly, cm-3
    material           switch   (default=1)
        material type
    silicon            boolean  [material]
        Select silicon material.
    oxide              boolean  [material]
        Select silicon dioxide (SiO2) material.
    oxynitride         boolean  [material]
        Select oxynitride material.
    nitride            boolean  [material]
        Select silicon nitride (Si3N4) material.
    poly               boolean  [material]
        Select polysilicon material.
    gas                boolean  [material]
        Select gas/ambient region.
    gaas               boolean  [material]
        Select gallium arsenide material.
    titanium           boolean  [material] [NEW]
        Boolean option under `material`.
    tisi2              boolean  [material] [NEW]
        Boolean option under `material`.
    molybdenum         boolean  [material] [NEW]
        Boolean option under `material`.
    cobalt             boolean  [material] [NEW]
        Boolean option under `material`.
    cosi2              boolean  [material] [NEW]
        Boolean option under `material`.
    nickel             boolean  [material] [NEW]
        Boolean option under `material`.
    nisi               boolean  [material] [NEW]
        Boolean option under `material`.
    nisi2              boolean  [material] [NEW]
        Boolean option under `material`.
    cosi               boolean  [material] [NEW]
        Boolean option under `material`.
    mater              switch   (default=2)
        second material switch for segregation coefficients
    /silicon           boolean  [mater]
        Boolean option under `mater`.
    /oxide             boolean  [mater]
        Boolean option under `mater`.
    /oxynitride        boolean  [mater]
        Boolean option under `mater`.
    /nitride           boolean  [mater]
        Boolean option under `mater`.
    /poly              boolean  [mater]
        Boolean option under `mater`.
    /gas               boolean  [mater]
        Boolean option under `mater`.
    /gaas              boolean  [mater]
        Boolean option under `mater`.
    /titanium          boolean  [mater] [NEW]
        Boolean option under `mater`.
    /tisi2             boolean  [mater] [NEW]
        Boolean option under `mater`.
    /molybdenum        boolean  [mater] [NEW]
        Boolean option under `mater`.
    /cobalt            boolean  [mater] [NEW]
        Boolean option under `mater`.
    /cosi2             boolean  [mater] [NEW]
        Boolean option under `mater`.
    /nickel            boolean  [mater] [NEW]
        Boolean option under `mater`.
    /nisi              boolean  [mater] [NEW]
        Boolean option under `mater`.
    /nisi2             boolean  [mater] [NEW]
        Boolean option under `mater`.
    /cosi              boolean  [mater] [NEW]
        Boolean option under `mater`.
    Seg.0              float    (default=1.0)
        Pre-exponential constant for Segregation
    Seg.E              float    (default=0.0)
        Activation energy for Segregation
    Trn.0              float    (default=1.0)
        Pre-exponential constant for transport cm/s
    Trn.E              float    (default=0.0)
        Activation energy for transport
    ss.clear           boolean  (default=false)
        reset the value list
    ss.temp            float   
        temperature half of solid solubility pair
    ss.conc            float   
        concentration half of solid solubility pair
