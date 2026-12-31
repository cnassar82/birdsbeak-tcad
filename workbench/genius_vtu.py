"""Minimal reader for Genius VTU files (appended base64 data, vtkZLibDataCompressor, UInt32 headers).

Shared by the workbench C-V test (electrical.py); moved here from decks/ucbcmos161/vtu.py.
"""
import base64
import math
import re
import struct
import zlib

import numpy as np

TYPES = {'Float32': '<f4', 'Float64': '<f8', 'Int32': '<i4', 'Int64': '<i8', 'UInt8': '<u1', 'UInt32': '<u4'}


def _array(app, offset, dtype, compressed):
    s = app[offset:]
    if not compressed:
        n = struct.unpack('<I', base64.b64decode(s[:8])[:4])[0]
        raw = base64.b64decode(s[:4 * math.ceil((4 + n) / 3)])[4:4 + n]
        return np.frombuffer(raw, dtype)
    nb = struct.unpack('<3I', base64.b64decode(s[:16]))[0]
    hlen = 4 * (3 + nb)
    hch = 4 * math.ceil(hlen / 3)
    h = struct.unpack(f'<{3 + nb}I', base64.b64decode(s[:hch])[:hlen])
    sizes = h[3:]
    data = base64.b64decode(s[hch:hch + 4 * math.ceil(sum(sizes) / 3)])
    out, pos = [], 0
    for c in sizes:
        out.append(zlib.decompress(data[pos:pos + c]))
        pos += c
    return np.frombuffer(b''.join(out), dtype)


def read(path):
    """{'points': (n,3), 'point': {name: array}, 'cell': {name: array}, 'regions': {id: (name, material)}}"""
    text = open(path, encoding='latin-1').read()
    compressed = 'vtkZLibDataCompressor' in text[:400]
    app = text[text.index('<AppendedData'):]
    app = app[app.index('_') + 1:]
    regions = {int(m[1]): (m[2], m[3]) for m in re.finditer(r'<region id="(\d+)" name="([^"]+)" material="([^"]+)"', text)}
    res = {'point': {}, 'cell': {}, 'regions': regions}
    for section, key in (('PointData', 'point'), ('CellData', 'cell'), ('Points', 'points'), ('Cells', 'cells')):
        m = re.search(f'<{section}[^>]*>(.*?)</{section}>', text, re.S)
        if not m:
            continue
        for d in re.finditer(r'<DataArray([^>]*)/?>', m[1]):
            attrs = dict(re.findall(r'(\w+)="([^"]*)"', d[1]))
            arr = _array(app, int(attrs['offset']), TYPES[attrs['type']], compressed)
            nc = int(attrs.get('NumberOfComponents', 1))
            if nc > 1:
                arr = arr.reshape(-1, nc)
            if key == 'points':
                res['points'] = arr
            else:
                res.setdefault(key, {})[attrs['Name']] = arr
    return res


EPS_0 = 8.854e-14   # F/cm
EPS_OX = 3.9 * EPS_0
INSULATOR_EPS = {'SiO2': 3.9 * EPS_0, 'Si3N4': 7.5 * EPS_0, 'HfO2': 22.0 * EPS_0}


def gate_charge(path, x_center=None, half_width=0.2, small_signal=False):
    """Gate charge per area (C/cm2) from Gauss's law in the gate oxide: Q = eps_ox E_y, with
    E_y = -dpsi/dy averaged (area-weighted) over the gate-insulator triangles whose centroid lies
    within x_center +- half_width um.  y points down, so the gate sits above the oxide.  With
    x_center None the window is centred on the middle of the oxide's x extent.
    small_signal: the in-phase charge of the AC solution in the file instead of the DC charge.
    """
    r = read(path)
    points, psi = r['points'], r['point']['potential[V]']
    if small_signal:
        amplitude, angle = (r['point'].get(f'potential_AC[V] {part}') for part in ('abs', 'angle'))
        if amplitude is None or angle is None:
            raise ValueError(f'{path}: no AC solution')
        psi = amplitude * np.cos(angle)
    connectivity, offsets = r['cells']['connectivity'], r['cells']['offsets']
    starts = np.concatenate([[0], offsets[:-1]])
    eps_mat = EPS_OX
    oxide = [rid for rid, (_, material) in r['regions'].items() if material == 'SiO2']
    if not oxide:
        for mat, eps in INSULATOR_EPS.items():
            oxide = [rid for rid, (_, material) in r['regions'].items() if material == mat]
            if oxide:
                eps_mat = eps
                break
    cells = np.where(np.isin(r['cell']['region'], oxide) & (offsets - starts == 3))[0]
    if not len(cells):
        raise ValueError(f'{path}: no gate insulator triangles')
    if x_center is None:
        xs = points[np.concatenate([connectivity[starts[c]:offsets[c]] for c in cells]), 0]
        x_center = (xs.min() + xs.max()) / 2
    charge = area_sum = 0.0
    for c in cells:
        tri = connectivity[starts[c]:offsets[c]]
        x, y = points[tri, 0], points[tri, 1]
        if abs(x.mean() - x_center) > half_width:
            continue
        a = np.array([[x[1] - x[0], y[1] - y[0]], [x[2] - x[0], y[2] - y[0]]])
        det = np.linalg.det(a)
        if abs(det) < 1e-14:
            continue
        gradient = np.linalg.solve(a, [psi[tri[1]] - psi[tri[0]], psi[tri[2]] - psi[tri[0]]])   # V/um
        area = abs(det) / 2
        charge += -eps_mat * gradient[1] * 1e4 * area
        area_sum += area
    if not area_sum:
        raise ValueError(f'{path}: no oxide triangles within {half_width} um of x = {x_center:g} um')
    return float(charge / area_sum)


def carrier_summary(path, x_center=None, half_width=0.2, sheet_depth_um=0.1):
    """Surface and near-surface carrier densities in silicon from a Genius VTU file.

    Returns dict with n_surf [cm-3], p_surf [cm-3], Ns_elec [cm-2], Ps_hole [cm-2], psi_surf [V],
    and net_bulk [cm-3] (median near-surface net doping) for the silicon triangles whose centroid
    lies within x_center +- half_width um.
    """
    r = read(path)
    points = r['points']
    pt = r['point']
    n_arr = next((pt[k] for k in ('elec_density[cm-3]', 'electron[cm-3]', 'Electron', 'electron') if k in pt), None)
    p_arr = next((pt[k] for k in ('hole_density[cm-3]', 'hole[cm-3]', 'Hole', 'hole') if k in pt), None)
    psi_arr = pt.get('potential[V]')
    if n_arr is None or p_arr is None:
        raise ValueError(f'{path}: missing electron/hole arrays (have {sorted(pt)})')
    net_arr = next((pt[k] for k in ('net_doping[cm-3]', 'NetDoping', 'net_doping') if k in pt), None)
    if net_arr is None and 'Nd[cm-3]' in pt and 'Na[cm-3]' in pt:
        net_arr = pt['Nd[cm-3]'] - pt['Na[cm-3]']
    connectivity, offsets = r['cells']['connectivity'], r['cells']['offsets']
    starts = np.concatenate([[0], offsets[:-1]])
    si_ids = [rid for rid, (_, material) in r['regions'].items() if material == 'Si']
    cells = np.where(np.isin(r['cell']['region'], si_ids) & (offsets - starts == 3))[0]
    if not len(cells):
        raise ValueError(f'{path}: no silicon triangles')
    all_si_nodes = np.unique(np.concatenate([connectivity[starts[c]:offsets[c]] for c in cells]))
    if x_center is None:
        xs = points[all_si_nodes, 0]
        x_center = float((xs.min() + xs.max()) / 2)
    tri_list = []
    for c in cells:
        tri = connectivity[starts[c]:offsets[c]]
        if abs(points[tri, 0].mean() - x_center) <= half_width:
            tri_list.append(tri)
    if not tri_list:
        tri_list = [connectivity[starts[c]:offsets[c]] for c in cells]
    tris = np.asarray(tri_list, dtype=np.int64)
    win_nodes = np.unique(tris)
    x_lo, x_hi = float(points[win_nodes, 0].min()), float(points[win_nodes, 0].max())
    width_um = max(x_hi - x_lo, 1e-6)
    y_surf = float(points[win_nodes, 1].min())
    ys_node = points[win_nodes, 1]
    surf_tol = 1e-4  # 0.1 nm
    surf_nodes = win_nodes[ys_node <= y_surf + surf_tol]
    if not len(surf_nodes):
        surf_nodes = win_nodes[np.argsort(ys_node)[:3]]
    n_surf = float(np.mean(n_arr[surf_nodes]))
    p_surf = float(np.mean(p_arr[surf_nodes]))
    psi_surf = float(np.mean(psi_arr[surf_nodes])) if psi_arr is not None else 0.0
    # Area-integrated sheet densities over the top sheet_depth_um of silicon (cm^-2 = integral n dy)
    coords = points[tris, :2]
    v1 = coords[:, 1] - coords[:, 0]
    v2 = coords[:, 2] - coords[:, 0]
    areas = 0.5 * np.abs(v1[:, 0] * v2[:, 1] - v1[:, 1] * v2[:, 0])
    y_cent = coords[:, :, 1].mean(axis=1)
    in_sheet = y_cent <= y_surf + sheet_depth_um
    if not np.any(in_sheet):
        in_sheet = np.ones(len(tris), dtype=bool)
    n_tri = n_arr[tris[in_sheet]].mean(axis=1)
    p_tri = p_arr[tris[in_sheet]].mean(axis=1)
    # Integral (n * dA) / width_um gives integral(n dy) in cm^-3 * um -> * 1e-4 for cm^-2
    ns_elec = float(np.sum(n_tri * areas[in_sheet]) / width_um * 1e-4)
    ps_hole = float(np.sum(p_tri * areas[in_sheet]) / width_um * 1e-4)
    net_bulk = 0.0
    if net_arr is not None:
        bulk_mask = (ys_node >= y_surf + 0.02) & (ys_node <= y_surf + 0.25)
        bulk_nodes = win_nodes[bulk_mask] if np.any(bulk_mask) else win_nodes
        net_bulk = float(np.median(net_arr[bulk_nodes]))
    return {
        'n_surf': n_surf, 'p_surf': p_surf, 'Ns_elec': ns_elec, 'Ps_hole': ps_hole,
        'psi_surf': psi_surf, 'net_bulk': net_bulk, 'y_surf': y_surf,
    }
