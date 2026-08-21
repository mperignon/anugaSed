"""
Erosion operators
"""

import numpy as num

from anuga import Dirichlet_boundary
from anuga.config import g
from anuga.operators.base_operator import Operator

from math import sqrt


# Coefficients of the polynomial fit that gives the near-bed concentration
# ratio d_star as a function of the Rouse number Z. Built once at import time
# rather than rebuilt on every call to deposition().
DEPOSITION_POLY_COEFFS = num.array([
    -2.83615213e+00,   5.74715420e+01,  -3.91878963e+02,
     1.14269529e+03,  -1.45387728e+03,   1.15735710e+03,
    -2.97363091e+02,   3.78936399e+01,   5.46546143e-01])


def _polyval(coeffs, x):
    """
    Horner evaluation of ``coeffs`` at ``x``, accumulating in place.

    num.polyval allocates two mesh-sized temporaries per coefficient. With
    nine coefficients over a mesh-sized array that is the bulk of the cost
    of deposition(). The operations are applied in the same order, so the
    result is bit-for-bit identical.
    """

    out = num.zeros_like(x)

    for c in coeffs:
        out *= x
        out += c

    return out


#===============================================================================
# Erosion and sed transport operator
#===============================================================================
class Sed_transport_operator(Operator):
    """
    Sed transport operator
    """

    def __init__(self, domain,
                 indices=None,
                 description = None,
                 label = None,
                 logging = False,
                 verbose = False,
                 startSed = True):

        Operator.__init__(self, domain, description, label, logging, verbose)

        self.startSed = startSed

        self.normals = self.domain.normals
        self.neighbours = self.domain.neighbours
        self.edgelengths = self.domain.edgelengths

        try:
            self.conc = self.domain.quantities['concentration'].centroid_values
        except KeyError:
            self.conc = None


        self.depth = self.domain.quantities['height'].centroid_values

        self.depth_e = self.domain.quantities['height'].edge_values
        self.xmom_e = self.domain.quantities['xmomentum'].edge_values
        self.ymom_e = self.domain.quantities['ymomentum'].edge_values

        self.porosity = 0.3
        self.c1 = 18.
        self.c2 = 0.4
        self.nu = 1.0e-6
        self.kappa = 0.408
        self.rho_s = 2650.
        self.rho_w = 1000.
        self.R = (self.rho_s - self.rho_w) / self.rho_w

        self.grain_size = 0.000065 # from Griffin et al 2014
        self.tau_crit = 0.088

        self.num_cells = len(self.depth)

        self.bdry_indices = None
        self.inflow_concentration = None

        self._inflow_cells = num.empty(0, dtype=int)
        self._inflow_edges = num.empty(0, dtype=int)

        if self.domain.boundary_map:
            self.initialize_inflow_boundary()

        self.dx = self.get_dx()

        self.initialize_arrays()




    def get_dx(self):

        edges = self.domain.get_edge_midpoint_coordinates()
        centroids = self.domain.centroid_coordinates

        # (num_cells, 3, 2): the three edge midpoints of every triangle,
        # measured from that triangle's own centroid
        offsets = num.abs(edges.reshape(-1, 3, 2) -
                          centroids[:, num.newaxis, :]) * 2.

        dxdy = offsets.max(axis=1)

        return (dxdy[:, 0] + dxdy[:, 1]).mean()



    def initialize_arrays(self):
        """
        Initialize sed transport arrays
        """

        self.edot = num.zeros((self.num_cells,))
        self.ddot = num.zeros((self.num_cells,))
        self.u_star = num.zeros((self.num_cells,))
        self.dzdt = num.zeros((self.num_cells,))
        self.dChdt = num.zeros((self.num_cells,))
        self.S = num.zeros((self.num_cells,))
        self.U = num.zeros((self.num_cells,))

        # scratch buffer reused by sediment_flux() on every timestep
        self.normal_vels = num.zeros((self.num_cells, 3))


    @property
    def grain_size(self):
        """Grain size in m"""
        return self.D50


    @grain_size.setter
    def grain_size(self, new_D50):
        """
        Set the grain size, update the quantities that use it.

        Parameters
        ----------
        new_D50 : float
            New grain size in m.
        """

        self.D50 = new_D50

        self.settlingvelocity = ((self.R * g * self.D50**2) /
                            ((self.c1 * self.nu) +
                            (0.75 * self.c2 * (self.R * g * self.D50**3)**0.5)))

        self.A = 5.7e-7
        self.Re = (sqrt(self.R * g * self.grain_size) * self.grain_size) / self.nu


    @property
    def tau_crit(self):
        """Critical shear stress for erosion, in Pa"""
        return self._tau_crit


    @tau_crit.setter
    def tau_crit(self, new_tau_crit):
        """
        Set the critical shear stress, update the erodibility that uses it.

        Parameters
        ----------
        new_tau_crit : float
            New critical shear stress in Pa.
        """

        self._tau_crit = new_tau_crit
        self.Ke = 0.2e-6 / new_tau_crit**(0.5)



    def set_inflow_concentration(self, bdry_conc):
        """
        Set the concentration of sediment in the flow
        along Dirichlet boundaries.

        Default value for inflow_concentration is the maximum of the
        quantity "concentration" when this operator is instantiated
        """

        self.inflow_concentration = bdry_conc



    def initialize_inflow_boundary(self):
        """
        Identify the Dirichlet boundaries indices
        """

        bdry_indices = []

        for tag in self.domain.tag_boundary_cells:

            B = self.domain.boundary_map[tag]

            if isinstance(B, Dirichlet_boundary):
                for i in self.domain.tag_boundary_cells[tag]:
                    bdry_indices.append(self.domain.boundary_cells[i])

        self.bdry_indices = num.array(bdry_indices, dtype=int)

        # Pre-compute the (cell, edge) pairs whose sediment flux has to come
        # from the inflow concentration. The mesh does not change, so this
        # replaces a per-timestep Python loop over every boundary cell.
        rows, self._inflow_edges = num.nonzero(
            self.neighbours[self.bdry_indices] < 0)
        self._inflow_cells = self.bdry_indices[rows]


    def __call__(self):
        """
        Apply rate to those triangles defined in indices

        indices == [], then don't apply anywhere
        indices == None, then apply everywhere
        otherwise apply for the specific indices
        """

        if not self.startSed:
            return

        if self.conc is None:
            self.conc = self.domain.quantities['concentration'].centroid_values

        if not self.inflow_concentration:
            self.inflow_concentration = self.conc.max()

        if self.bdry_indices is None or self.bdry_indices.size == 0:
            self.initialize_inflow_boundary()

        self.edot[:] = 0
        self.ddot[:] = 0
        self.u_star[:] = 0
        self.conc[self.depth <= 0.01] = 0.

        self.ind = (self.depth > 0.1)

        self.update_quantities()




    def calculate_energy_slope(self):
        """
        Calculate the energy slope of the flow from the gradient of the bed
        """

        quant = self.domain.quantities['elevation']
        quant.compute_gradients()

        gx = quant.x_gradient / self.dx
        gy = quant.y_gradient / self.dx

        num.sqrt(gx * gx + gy * gy, out=self.S)

        # cap the slope at half of its mean, evaluated before the capping
        num.minimum(self.S, self.S.mean() / 2, out=self.S)

        return self.S



    def calculate_velocity(self):
        """
        Calcultes the magnitude of the flow velocity using flux limiting, as described
        in section 16.5 of the ANUGA docs
        """

        ho = 1e-6

        denom = self.depth * self.depth + ho

        xvel = (self.xmom_c * self.depth) / denom
        yvel = (self.ymom_c * self.depth) / denom

        num.sqrt(xvel * xvel + yvel * yvel, out=self.U)

        return self.U



    def update_quantities(self):
        """
        Calculates erosion and deposition, moves sediment, and updates the centroid values
        of elevation and concentration to model topographic change
        """

        self.dt = self.get_timestep()

        if self.ind.any():

            self.U = self.calculate_velocity()

            self.S = self.calculate_energy_slope()

            self.u_star[self.ind] = num.sqrt(g * self.S[self.ind] * self.depth[self.ind])

            self.edot[self.ind] = self.erosion()
            self.ddot[self.ind] = self.deposition()

            num.minimum(self.edot, 0.001, out=self.edot)
            num.minimum(self.ddot, 0.001, out=self.ddot)

        num.subtract(self.edot, self.ddot, out=self.dChdt)
        num.divide(self.dChdt, -(1. - self.porosity), out=self.dzdt)

        self.update_concentration(self.dChdt)

        self.sediment_flux()

        self.update_bed(self.dzdt)


    def update_bed(self, dzdt):
        """
        Updates the elevation of the bed at centroids based on erosion and deposition
        """

        change = dzdt * self.dt

        # limit the bed change to 1 mm per timestep
        num.clip(change, -0.001, 0.001, out=change)

        self.elev_c += change
        self.depth -= change

        self.domain.set_quantity('elevation', self.elev_c, location='centroids')
        self.domain.set_quantity('height', self.depth, location='centroids')



    def erosion(self):
        """
        Calculates the erosion rate as an excess shear stress.

        Returns the rate at the wet cells (self.ind) only.
        """

        shear_stress = self.rho_w * self.u_star[self.ind]**2

        edot = self.Ke * (shear_stress - self.tau_crit)

        return num.maximum(edot, 0.0, out=edot)


    def deposition(self):
        """
        Calculate the deposition rate following Davy and Lague (2004).

        Returns the rate at the wet cells (self.ind) only.
        """

        Z = self.settlingvelocity / (self.kappa * self.u_star[self.ind])

        self.d_star = _polyval(DEPOSITION_POLY_COEFFS, Z)

        steep = Z > 4
        self.d_star[steep] = -20000 + 10000 * Z[steep]

        ddot = self.d_star * self.conc[self.ind] * self.settlingvelocity

        return num.maximum(ddot, 0.0, out=ddot)


    def update_concentration(self, dChdt):
        """
        Updates the centroid values of concentration based on the volume of material
        that was added or removed from the water column through erosion and deposition
        """

        num.minimum(self.conc, 0.2, out=self.conc)

        ind = self.ind

        # sediment vol already in the water column
        sed_vol_in_cell = self.conc[ind] * self.depth[ind] * self.areas[ind]

        # sediment vol added or removed from the water column
        change_sed_vol = dChdt[ind] * self.areas[ind] * self.dt

        # change in sed vol
        new_sed_vol = num.maximum(sed_vol_in_cell + change_sed_vol, 0)

        self.conc[:] = 0.
        self.conc[ind] = new_sed_vol / (self.depth[ind] * self.areas[ind])

        num.minimum(self.conc, 0.2, out=self.conc)


    def sediment_flux(self):
        """
        Calculates the flux of sediment between cells based on the flux of water
        to calculate the new concentration at centroids

        Assumes that sediment moves at the same speed as the flow

        Negative edge fluxes are inwards and must use the concentration of the neighbour
        Positive edge fluxes are outwards and use the concentration of the cell
        """

        ind = self.ind

        normal_vels = self.normal_vels
        normal_vels[:] = 0.

        normal_vels[ind,:] = ((self.normals[ind,0::2] *
                               self.xmom_e[ind,:] +
                               self.normals[ind, 1::2] *
                               self.ymom_e[ind,:]) /
                               self.depth_e[ind,:])


        edge_flux = (self.depth_e * self.edgelengths * normal_vels * self.dt)

        sed_flux = edge_flux * self.conc[:,num.newaxis]

        inwards = edge_flux < 0

        sed_flux[inwards] = (edge_flux[inwards] *
                             self.conc[self.neighbours[inwards]])

        sed_flux[self._inflow_cells, self._inflow_edges] = (
            edge_flux[self._inflow_cells, self._inflow_edges] *
            self.inflow_concentration)

        sed_vol_change = -num.sum(sed_flux, axis=1)

        sed_vol_in_cell = self.conc[ind] * self.depth[ind] * self.areas[ind]
        new_sed_vol_in_cell = num.maximum(
            sed_vol_in_cell + sed_vol_change[ind], 0)

        self.conc[:] = 0.
        self.conc[ind] = (new_sed_vol_in_cell /
                          (self.depth[ind] * self.areas[ind]))

        num.minimum(self.conc, 0.2, out=self.conc)

        self.domain.quantities['concentration'].\
                set_values(self.conc, location = 'centroids')




    def parallel_safe(self):
        """If Operator is applied independently on each cell and
        so is parallel safe.
        """
        return False


    def statistics(self):

        message = self.label + ': Sed_operator'
        message = message + ' on triangles '+ str(self.indices)
        return message


    def timestepping_statistics(self):
        from anuga import indent

        message  = indent + self.label + ': Sed_operator, time '
        message += str(self.get_time())
        return message
