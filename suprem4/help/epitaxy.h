NAME
    epitaxy  [NEW in Bird's Beak TCAD]

SYNOPSIS
    Grow a single-crystal silicon epitaxial layer with optional in-situ doping and interleaved thermal diffusion.

PARAMETERS
    silicon            boolean  (default=true) [NEW]
        grow single-crystal silicon (default)
    thickness          float    (default=0.0) [NEW]
        epitaxial layer thickness (um)
    rate               float    (default=0.0) [NEW]
        epitaxial growth rate (um/min)
    time               float    (default=0.0) [NEW]
        growth duration (min)
    temperature        float    (default=0.0) [NEW]
        growth or starting temperature (C)
    t.final            float    [NEW]
        final temperature for a linear ramp (C)
    t.rate             float    [NEW]
        temperature ramp rate (C/min)
    max.dtemp          float    (default=5.0) [NEW]
        maximum temperature change per diffusion step during a ramp (C)
    divisions          integer  (default=0) [NEW]
        total vertical grid divisions in the grown layer (0: auto)
    dy                 float    (default=0.0) [NEW]
        target vertical grid spacing in the grown layer when divisions is omitted (um)
    steps              integer  (default=0) [NEW]
        number of interleaved growth/diffusion slices when time > 0 (0: auto)
    space              float    (default=0.0) [NEW]
        optional lateral point spacing passed to deposit (um)
    boron              float    [NEW]
        in-situ boron concentration (cm^-3)
    phosphorus         float    [NEW]
        in-situ phosphorus concentration (cm^-3)
    arsenic            float    [NEW]
        in-situ arsenic concentration (cm^-3)
    antimony           float    [NEW]
        in-situ antimony concentration (cm^-3)
    gallium            float    [NEW]
        in-situ gallium concentration (cm^-3)
    c.boron            float    [NEW]
        in-situ boron concentration, Athena alias (cm^-3)
    c.phosphor         float    [NEW]
        in-situ phosphorus concentration, Athena alias (cm^-3)
    c.arsenic          float    [NEW]
        in-situ arsenic concentration, Athena alias (cm^-3)
    c.antimony         float    [NEW]
        in-situ antimony concentration, Athena alias (cm^-3)
    c.gallium          float    [NEW]
        in-situ gallium concentration, Athena alias (cm^-3)
