"""The band path, shared by make_inputs.py and analyse.py (stdlib only). Pcmn axes, crystal coordinates."""
P = dict(G=(0, 0, 0), X=(.5, 0, 0), Y=(0, .5, 0), Z=(0, 0, .5), S=(.5, .5, 0), T=(0, .5, .5), R=(.5, .5, .5))
# control segments must come out degenerate (symmetry); test segments may split. analyse.py reads the same list.
SEGMENTS = [("G", "X", "control"), ("Y", "G", "control"), ("G", "Z", "control"), ("X", "Y", "test"), ("T", "X", "test"), ("G", "S", "test"), ("Z", "R", "test")]
NSEG = 20      # intervals per segment, 21 k-points each
