#!/usr/bin/env python3
"""Self-consistent 1D Schroedinger-Poisson solution of a metal / SiO2 / p-silicon capacitor in inversion at 300 K: the
reference for the density gradient (test_genius_quantum_mos.py). Independent of Genius.

Electrons fill the subbands of both ladders of (100) silicon; their wave functions reach into the oxide (barrier 3.15 eV,
mass 0.5 m0). Holes are a Fermi-Dirac bulk gas, the doping is fully ionized, and there is no band-gap narrowing.
classical=True treats the electrons as a Fermi-Dirac bulk gas too, so that the quantum shift is that of one code.
"""
import numpy as np
from scipy.linalg import eigh_tridiagonal, solve_banded
from scipy.optimize import brentq

Q, M0, HBAR, EPS0, KT = 1.602176634e-19, 9.1093837e-31, 1.054571817e-34, 8.8541878e-12, 0.0258520     # SI, KT in eV
EPS_SI, EPS_OX = 11.7*EPS0, 3.9*EPS0
AFFINITY, GAP, NV = 4.17, 1.124, 3.1e25                    # eV, eV, m^-3
BARRIER, OXIDE_MASS = 3.15, 0.5
LADDERS = ((0.916, 0.19, 2), (0.19, np.sqrt(0.19*0.916), 4))           # mass across, mass along the surface, valleys
NC = 6*2*((0.916*0.19**2)**(1/3)*M0*KT*Q/(2*np.pi*HBAR**2))**1.5        # the same masses in the bulk


def fermi_half(x):
    """Normalized Fermi integral of order 1/2 (Bednarczyk)"""
    a = x**4 + 50 + 33.6*x*(1 - 0.68*np.exp(-0.17*(x + 1)**2))
    return 1/(np.exp(-x) + 0.75*np.sqrt(np.pi)*a**-0.375)


def subband_density(depth, phi, ec_bulk, step=5e-11, tail=1.5e-9, box=6e-8):
    """Electrons (m^-3) at each depth of the potential phi; below the box the bulk formula"""
    y = np.arange(-round(tail/step), round(box/step))*step
    oxide = y < 0
    edge = ec_bulk - np.interp(np.maximum(y, 0), depth, phi) + BARRIER*oxide
    density = np.zeros(len(y))
    for across, along, valleys in LADDERS:
        inverse = 1/np.where(oxide, OXIDE_MASS, across)
        hop = HBAR**2/(2*M0*step**2*Q)*np.concatenate([inverse[:1], (inverse[1:] + inverse[:-1])/2, inverse[-1:]])
        levels, psi = eigh_tridiagonal(edge + hop[:-1] + hop[1:], -hop[1:-1], select="v",
                                       select_range=(-50, min(12*KT, edge[-1] + 0.2)))
        density += psi**2/step @ (valleys*along*M0*KT*Q/np.pi/HBAR**2*np.logaddexp(0, -levels/KT))
    n = np.interp(depth, y, density)
    deep = depth > 0.8*box
    n[deep] = np.maximum(n[deep], NC*fermi_half((phi[deep] - ec_bulk)/KT))
    return n


def solve(doping, oxide, gate_voltage, work_function=4.17, classical=False, phi=None):
    """(electrons per m^2, their mean depth in m, potential); doping in m^-3, oxide thickness in m"""
    ec_bulk = GAP + KT*brentq(lambda x: NV*fermi_half(x) - doping, -20, 10)        # Ec - Ef deep in the silicon
    bulk = GAP/2 + abs(ec_bulk - GAP/2)
    width = np.sqrt(2*EPS_SI*bulk/Q/doping)
    depth, h = [0.0], 5e-11
    while depth[-1] < max(4*width, 1.5e-7):
        depth.append(depth[-1] + h)
        h = min(1.06*h, 5e-9) if depth[-1] > 1.2e-8 else h
    depth = np.array(depth)
    gaps = np.diff(depth)
    volume = np.concatenate([gaps/2, [0]]) + np.concatenate([[0], gaps/2])
    drive = gate_voltage - (work_function - AFFINITY - ec_bulk)                    # beyond flat band
    if phi is None:
        phi = min(bulk, max(drive, 0))*np.maximum(0, 1 - depth/width)**2

    def electrons(phi):
        return NC*fermi_half((phi - ec_bulk)/KT) if classical else subband_density(depth, phi, ec_bulk)
    n = electrons(phi)
    for _ in range(200):
        start, n_start = phi, n
        for _ in range(60):                       # Poisson with the electrons following the potential as exp(phi/kT)
            n = n_start*np.exp(np.clip((phi - start)/KT, -30, 30))
            p, more = (NV*fermi_half((ec_bulk - GAP - phi)/KT + d) for d in (0, 1e-4))
            flux = EPS_SI*np.diff(phi)/gaps
            rest = Q*(p - n - doping)*volume + np.append(flux, 0) - np.append(0, flux)
            rest[0] += EPS_OX/oxide*(drive - phi[0])
            slope = -Q*(n + (more - p)/1e-4)/KT*volume - EPS_SI*(np.append(1/gaps, 0) + np.append(0, 1/gaps))
            slope[0] -= EPS_OX/oxide
            band = np.array([np.append(0, EPS_SI/gaps), slope, np.append(EPS_SI/gaps, 0)])
            rest[-1], band[1, -1], band[2, -2] = 0, 1, 0                              # phi = 0 deep in the silicon
            step = np.clip(solve_banded((1, 1), band, -rest), -0.1, 0.1)
            phi = phi + step
            if abs(step).max() < 1e-10:
                break
        n = electrons(phi)
        if abs(phi - start).max() < 1e-7:
            total = (n*volume).sum()
            return total, (n*volume*depth).sum()/total, phi
    raise RuntimeError(f"Schroedinger-Poisson: no convergence at {gate_voltage} V")


def curve(doping, oxide, voltages, **options):
    """(electrons per cm^2, mean depth in nm) at each gate voltage; doping in cm^-3, oxide in nm"""
    result, phi = [], None
    for v in voltages:
        total, mean, phi = solve(doping*1e6, oxide*1e-9, v, phi=phi, **options)
        result.append((total*1e-4, mean*1e9))
    return np.array(result).T


if __name__ == "__main__":
    print("Na (cm^-3)  oxide (nm)  Vg (V)  electrons (cm^-2) and mean depth (nm): quantum, classical")
    for doping in (1e17, 5e17, 2e18):
        for oxide in (1.5, 3, 8):
            volts = np.arange(0.5, 2.51, 0.5)
            quantum, bulk = curve(doping, oxide, volts), curve(doping, oxide, volts, classical=True)
            for k, v in enumerate(volts):
                print(f"{doping:8.0e} {oxide:8g} {v:10.1f}   {quantum[0][k]:.3e} {quantum[1][k]:7.2f}   {bulk[0][k]:.3e} {bulk[1][k]:7.2f}")
