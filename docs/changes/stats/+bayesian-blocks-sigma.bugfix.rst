Fixed ``bayesian_blocks`` with ``fitness="measures"`` so that each measurement
keeps its uncertainty when the observation times are sorted. Previously,
unsorted input could introduce or hide change points.
