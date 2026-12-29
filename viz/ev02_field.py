"""Axisymmetric single-layer Laplace solution for a sphere-on-cone facing a plane."""
import numpy as np
from scipy.special import ellipkm1
from scipy.linalg import solve


def panels(n, *, radius=4., height=1600., theta=3*np.pi/4, flank_slope=.22, flank_spacing=1.):
    # Lengths in nm. Li et al. Fig. 2 and Methods give R and H/R.
    # Approximate Supplementary Fig. 3 by a 135 degree arc and a 0.22 flank slope.
    if (not np.all(np.isfinite([radius, height, theta, flank_slope, flank_spacing]))
            or radius <= 0 or not 0 < theta < np.pi or flank_slope <= 0
            or flank_spacing <= 0 or height <= radius*(1-np.cos(theta)) or n < 8):
        raise ValueError("Invalid sphere-on-cone geometry or mesh")
    neck = radius*np.sin(theta)
    length = height-radius*(1-np.cos(theta))
    base = neck+flank_slope*length
    t = np.linspace(0., 1., n+1)
    angle = theta*t
    # Flank clustering length in nm; EV-02 uses the original 1 nm.
    depth = np.geomspace(flank_spacing, length+flank_spacing, 2*n+1)-flank_spacing
    # Plane of the pole is z=0. Close the cathode with a non-emitting back disk.
    r = np.r_[radius*np.sin(angle), neck+flank_slope*depth[1:], base*(1-t[1:])]
    z = np.r_[radius*(np.cos(angle)-1), -height+length-depth[1:], -height+0*t[1:]]
    return r, z


def kernel(r, dz, source):
    # Azimuthally integrated Coulomb kernel, including source radius and 1/(4π).
    # ellipkm1 takes the complementary parameter, stable near coincident rings.
    square = (r+source)**2+dz**2
    return source*ellipkm1(((r-source)**2+dz**2)/square)/(np.pi*np.sqrt(square))


def field(gap, n, **geometry):
    if gap <= 0 or n < 8:
        raise ValueError("Invalid gap or mesh")
    r, z = panels(n, **geometry)
    normal, area = solve_surface(r, z, gap)
    return normal[:3*n], area[:3*n]


def surface_matrix(r, z, gap):
    dr, dz = np.diff(r), np.diff(z)
    r, z = r[:-1]+dr/2, z[:-1]+dz/2
    ds = np.hypot(dr, dz)
    nodes, weights = np.polynomial.legendre.leggauss(12)
    matrix = np.zeros((len(r), len(r)))
    diagonal = np.diag_indices(len(r))
    for t, w in zip(nodes/2, weights/2):
        a, b = r+t*dr, z+t*dz
        # Opposite image across z=gap fixes zero potential on the anode.
        block = kernel(r[:, None], z[:, None]-b, a)-kernel(r[:, None], z[:, None]+b-2*gap, a)
        # Subtract -ln|t|/(2π) on self panels and integrate it analytically.
        block[diagonal] += np.log(abs(t))/(2*np.pi)
        matrix += w*block
    matrix[diagonal] += (1+np.log(2))/(2*np.pi)
    matrix *= ds
    return matrix, 2*np.pi*r*ds


def solve_surface(r, z, gap):
    matrix,area=surface_matrix(r,z,gap)
    # Unit cathode potential magnitude. Surface charge / epsilon0 gives field in V/nm.
    normal = solve(matrix, np.ones(len(area)))
    if not np.all(np.isfinite(normal)) or np.min(normal) < 0:
        raise ValueError("Invalid surface field")
    return normal, area
