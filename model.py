"""Microscopic loop transfer matrices. Angstroms, mu_B, mT and mbarn/f.u."""
import numpy as np
from scipy.special import gammainc, roots_hermitenorm
from numpy.polynomial.legendre import leggauss

CELL = np.array([3.82, 3.89, 11.68])
AREA = CELL[0]*CELL[1]/8
MU_B = 9.2740100783e-24
FWHM = np.sqrt(8*np.log(2))
WIDTH = (0.016, 0.016, 0.62)
SITES = dict(chain=(.15, .44, .071), apex=(.275, 0., .1333),
             O4=(0., 0., .159), O2=(.5, 0., .355), O3=(0., .5, .355))


def paths(domain=1):
    """Each segment is multiplied by the current scale and its four weights.

    Coordinates start at chain Cu. Basis = planar and apical in the
    bilayer-even sector, then the same in the bilayer-odd sector.
    """
    for z, za, parity in ((.355, .159, 1), (.645, .841, -1)):
        for sign in (-1, 1):
            cu, ox, oy, ap = CELL * np.array([[0, 0, z], [sign/2, 0, z],
                                              [0, sign*domain/2, z], [0, 0, za]])
            for start, end, p, a in ((cu, ox, 1, 1), (ox, oy, 1, 0),
                                     (ox, ap, 0, 1), (ap, oy, 0, 1),
                                     (oy, cu, 1, 1)):
                yield start, end, sign*domain*np.array([p, a, parity*p, parity*a])


def moment(hkl, smear=0., domain=1):
    """Magnetic amplitude M_perp in mu_B for each current basis vector."""
    q = (2*np.pi/CELL) * np.atleast_2d(hkl)
    j = np.zeros((len(q), 3, 4), dtype=complex)
    for x, y, w in paths(domain):
        d = y-x
        phase = np.exp(1j*(q@((x+y)/2))) * np.sinc(q@d/(2*np.pi))
        j += phase[:, None, None] * np.outer(d, w)
    q2 = (q*q).sum(axis=1)
    assert np.max(np.abs(np.einsum('ni,nij->nj', q, j))) < 2e-12
    factor = -1j*np.exp(-.5*smear**2*q2)/(AREA*q2)
    return factor[:, None, None]*np.cross(q[:, :, None], j, axis=1)


def folded(L, smear, *, d7=False, n=8, width=WIDTH, kfactor=1., d7_average=False):
    """Twin-averaged (H,0,L) SF transfer in a fixed orthogonal frame.

    Returns Hermitian quadratic forms for M along Q0, in-plane normal
    to Q0 and along the vertical. Only the real part enters.
    """
    h = .0195 if d7 else .08
    inst = np.array([h, h*kfactor, .20])/FWHM
    if d7_average:
        inst[0] = np.inf
    sig = np.array(width)/FWHM
    joint = 1/np.sqrt(1/sig**2 + 1/inst**2)
    x, p = roots_hermitenorm(n)
    grid = np.array(np.meshgrid(x, x, x, indexing='ij')).reshape(3, -1).T
    weights = np.prod(np.meshgrid(p, p, p, indexing='ij'), axis=0).ravel()/(2*np.pi)**1.5
    out = np.zeros((3, 4, 4))
    for m in range(round(L)-2, round(L)+3):
        center = np.array([1, 0, m])
        obs = np.array([1., 0., L])
        scale = np.prod(joint/sig)*np.exp(-.5*(m-L)**2/(sig[2]**2+inst[2]**2))
        if scale < 1e-14:
            continue
        points = center+(obs-center)*(joint/inst)**2+joint*grid
        for xaxis, yaxis in ((0, 1), (1, 0)):
            order = [xaxis, yaxis, 2]
            q0 = obs[order]/CELL
            q0 /= np.linalg.norm(q0)
            vertical = np.eye(3)[yaxis]
            frame = np.array([q0, np.cross(q0, vertical), vertical])
            # Reversing domain is equivalent to reflecting the integration
            # variable transverse to the scattering plane, up to signs.
            amp = frame @ moment(points[:, order], smear)
            out += (.5*71.8*scale)*np.einsum('n,nik,nil->ikl', weights, amp, amp.conj()).real
    return out


def field_per_cell(rel, domain, smear, quad):
    """Biot-Savart, one field per translated cell and per current basis.

    'rel' is the observation point relative to each cell's origin.
    For a finite wire width convolve the whole closed path with a
    normalized spherical Gaussian, as in moment(). The unsmeared
    segment formula is exact. Replace only near-segment entries by
    Gaussian quadrature. A segment collinear with the site contributes
    zero in this symmetric regularization, including at a vertex.
    """
    t, gw = leggauss(quad)
    out = np.zeros((len(rel), 3, 4))
    for x, y, w in paths(domain):
        delta = y-x
        length = np.linalg.norm(delta)
        axis = delta/length
        r = rel-x
        z = r@axis
        perp = r-z[:, None]*axis
        rho2 = (perp*perp).sum(1)
        mask = rho2 > 1e-20
        integr = np.zeros(len(z))
        v, rr = z[mask], rho2[mask]
        integr[mask] = (v/np.sqrt(rr+v*v) - (v-length)/np.sqrt(rr+(v-length)**2))/rr
        if smear:
            near = mask & (rho2+(z-z.clip(0, length))**2 < (10*smear)**2)
            r2 = rho2[near, None]+(z[near, None]-(t+1)*length/2)**2
            integr[near] = length/2*((gammainc(1.5, .5*r2/smear**2)*r2**(-1.5))@gw)
        b = np.cross(axis, perp)*integr[:, None]
        out += b[:, :, None]*w
    return out * (1e-7*MU_B*1e30*1000/AREA)


def grid(nx, nz):
    coords = [np.arange(-n, n+1) for n in (nx, nx, nz)]
    cells = np.array(np.meshgrid(*coords, indexing='ij')).reshape(3, -1).T
    return cells, coords


def covariance(site, smear, nx=20, nz=4, quad=32, width=WIDTH, *, domains=(1, -1)):
    """Field covariance in mT², with the last two indices contracted with C."""
    cells, axes = grid(nx, nz)
    site_xyz = SITES[site] if isinstance(site, str) else np.asarray(site)
    rel = (site_xyz-cells)*CELL
    ans = np.zeros((3, 3, 4, 4))
    for domain in domains:
        b = field_per_cell(rel, domain, smear, quad)
        weighted = b.reshape(*(len(x) for x in axes), -1)
        # Multiply by separable real-space covariance, preserving all
        # interference terms between cells, triangles, paths and layers.
        for axis, fwhm in zip(axes, width):
            rho = np.exp(-.5*(2*np.pi*fwhm/FWHM*np.subtract.outer(axis, axis))**2)
            weighted = np.moveaxis(np.tensordot(rho, weighted, axes=(1, 0)), 0, -2)
        ans += np.einsum('nia,njb->ijab', b, weighted.reshape(b.shape), optimize=True)/len(domains)
    return ans


def controls():
    peaks = np.array([[1,0,0], [0,1,0], [0,2,0]])
    value = np.linalg.norm(moment(peaks)[:, :, 0], axis=1)
    print('Croft (100) (010) (020) per triangle', value)
    assert np.max(abs(value-[2.55, 2.55, 1.27])) < .01
    cells, _ = grid(45, 3)
    field = .05*10*field_per_cell((SITES['O4']-cells)*CELL, 1, 0, 16).sum(0)[:, 0]
    print('OC1 comparison O4 at 0.05 mu_B (G)', field)
    assert np.max(abs(field-[23.673, 24.626, 0])) < .05
    print('Transfer controls PASS')


if __name__ == '__main__':
    controls()
