# Licensed under a 3-clause BSD style license - see LICENSE.rst

from typing import Final

from astropy import units as u
from astropy.coordinates.baseframe import frame_transform_graph
from astropy.coordinates.matrix_utilities import matrix_transpose, rotation_matrix
from astropy.coordinates.transformations import DynamicMatrixTransform

from .fk5 import FK5
from .icrs import ICRS
from .utils import EQUINOX_J2000

# B-matrix from USNO circular 179.
_ICRS_TO_FK5_J2000_MAT: Final = (
    rotation_matrix(19.9 * u.mas, "x")
    @ rotation_matrix(9.1 * u.mas, "y")
    @ rotation_matrix(-22.9 * u.mas, "z")
)
_ICRS_TO_FK5_J2000_MAT.flags.writeable = False


@frame_transform_graph.transform(DynamicMatrixTransform, ICRS, FK5)
def icrs_to_fk5(icrscoord, fk5frame):
    # ICRS is by design very close to J2000 equinox
    pmat = fk5frame._precession_matrix(EQUINOX_J2000, fk5frame.equinox)
    return pmat @ _ICRS_TO_FK5_J2000_MAT


# can't be static because the equinox is needed
@frame_transform_graph.transform(DynamicMatrixTransform, FK5, ICRS)
def fk5_to_icrs(fk5coord, icrsframe):
    # ICRS is by design very close to J2000 equinox
    pmat = fk5coord._precession_matrix(fk5coord.equinox, EQUINOX_J2000)
    return matrix_transpose(_ICRS_TO_FK5_J2000_MAT) @ pmat
