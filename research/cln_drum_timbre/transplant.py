"""Prepare compatible P1 meshes and evaluate transplantation weights."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.io import mmread
from scipy.linalg import eigh

POLYGONS = [
    [(-3,1),(-1,3),(-1,1),(3,1),(3,-1),(1,-3),(1,-1),(-1,-1)],
    [(-3,1),(-3,3),(-1,3),(-1,1),(1,1),(3,-1),(1,-1),(1,-3)],
]
DISTINGUISHED = [
    [(1,-1),(3,-1),(1,1)],
    [(1,-1),(-1,-1),(1,1)],
]
BCDS = [
    [[(2,7),(3,11),(5,12),(8,18),(13,14),(15,17),(16,20)],
     [(0,17),(3,8),(4,12),(6,13),(9,19),(14,15),(16,18)],
     [(1,8),(2,16),(4,11),(5,19),(7,14),(10,17),(13,20)]],
    [[(0,1),(4,17),(7,12),(9,16),(10,20),(11,13),(15,19)],
     [(0,20),(3,16),(6,11),(8,15),(9,19),(10,12),(14,18)],
     [(1,8),(2,16),(4,11),(5,19),(7,14),(10,17),(13,20)]],
]


def reflect(tile, i):
    a, b = tile[(i+1)%3], tile[(i+2)%3]
    d = b-a
    result = tile.copy()
    result[i] = 2*(a+d*((tile[i]-a)@d)/(d@d))-tile[i]
    return result


def inside(point, poly):
    x, y = point
    return sum((a[1] > y) != (b[1] > y) and
               x < a[0]+(y-a[1])*(b[0]-a[0])/(b[1]-a[1])
               for a,b in zip(poly, poly[1:]+poly[:1])) % 2


def key(point):
    return tuple(np.round(point, 10))


def propeller(which):
    tiles = [np.array(DISTINGUISHED[which], dtype=float)]
    signs = [1]
    perm = []
    for tile, sign in zip(tiles, signs):
        neighbors = []
        for i in range(3):
            candidate = reflect(tile, i).round()
            if not inside(candidate.mean(axis=0), POLYGONS[which]):
                neighbors.append(len(perm))
                continue
            matches = [j for j,t in enumerate(tiles) if np.array_equal(t,candidate)]
            if not matches:
                tiles.append(candidate)
                signs.append(-sign)
                if len(tiles) > 7:
                    raise ValueError("Invalid propeller tiling")
            neighbors.append(matches[0] if matches else len(tiles)-1)
        perm.append(neighbors)
    assert len(tiles) == 7
    return np.array(tiles), np.array(perm), np.array(signs)


def point_tiles(which, vertex):
    permutations = np.tile(np.arange(21), (3,1))
    for i, swaps in enumerate(BCDS[which]):
        for a,b in swaps:
            permutations[i,a], permutations[i,b] = b,a
    base = np.array([(0,0),(1,0),(.69,.69*np.sqrt(3))])
    tiles = {0: np.roll(base, vertex, axis=0)}
    queue = [0]
    for j in queue:
        for i, other in enumerate(permutations[:,j]):
            if j == other:
                continue
            candidate = reflect(tiles[j], i)
            if other not in tiles:
                tiles[other] = candidate
                queue.append(other)
            elif not np.allclose(tiles[other], candidate, atol=1e-10):
                raise ValueError("Inconsistent triangle angles")
    tiles = np.array([tiles[i] for i in range(21)])
    assert len({key(t.mean(axis=0)) for t in tiles}) == 21
    point = key(tiles[(2,4)[which],vertex])
    return tiles, point


def emit_mesh(tiles, n, point=None):
    points, cells, groups, ids = [], [], [], {}
    for tile in tiles:
        group = []
        a,b,c = tile
        def node(i,j):
            p = key(a+(i*(b-a)+j*(c-a))/n)
            if p not in ids:
                ids[p] = len(points)+1
                points.append(p)
            return ids[p]
        for i in range(n):
            for j in range(n-i):
                group.append([node(i,j),node(i+1,j),node(i,j+1)])
                if i+j < n-1:
                    group.append([node(i+1,j),node(i+1,j+1),node(i,j+1)])
        for tri in group:
            p,q,r = np.array([points[i-1] for i in tri])
            if np.linalg.det([q-p,r-p]) < 0:
                tri[1],tri[2] = tri[2],tri[1]
        cells.extend(group)
        groups.append(group)
    return {"points": points, "cells": cells, "point": point}


def prepare(root):
    for i in range(2):
        root.joinpath(f"gww{i+1}-tiles.json").write_text(json.dumps(propeller(i)[0].tolist()))
    for vertex in range(3):
        try:
            layouts = [point_tiles(i,vertex) for i in range(2)]
        except ValueError:
            continue
        break
    else:
        raise ValueError("No compatible 60 degree vertex")
    for i, (tiles,point) in enumerate(layouts,1):
        root.joinpath(f"point{i}-input.json").write_text(json.dumps(emit_mesh(tiles,8,point)))


def incidence(p1,p2):
    unused = {(i,j) for i in range(7) for j in range(7)}
    while unused:
        orbit = [min(unused)]
        seen = set(orbit)
        for i,j in orbit:
            for a,b in zip(p2[i],p1[j]):
                if (a,b) not in seen:
                    orbit.append((a,b))
                    seen.add((a,b))
        if len(orbit) == 21:
            n = np.zeros((7,7),dtype=int)
            n[tuple(np.array(orbit).T)] = 1
            assert np.array_equal(n.T@n,2*np.eye(7)+1)
            return n
        unused -= seen
    raise ValueError("No Fano orbit")


def solve(root, name):
    meta = json.loads(root.joinpath(name+".json").read_text())
    k = mmread(root/(name+"-k.mtx")).toarray()
    m = mmread(root/(name+"-m.mtx")).toarray()
    vals, vecs = eigh(k,m,subset_by_index=(0,64))
    residual = np.max(np.linalg.norm(k@vecs-(m@vecs)*vals,axis=0) /
                      np.linalg.norm(k@vecs,axis=0))
    assert residual < 1e-6
    return vals, vecs, meta, k, m


def torsion_residue(k, points, cells, free):
    """Evaluate physical P1 torsion modulo a prime with exact integer data."""
    prime = 65521
    # Crossed cells have area 1/64, so each triangle contributes 1/192.
    load = np.bincount(cells.ravel(), minlength=len(points))[free]
    stiffness = np.rint(2*k).astype(np.int64)
    np.testing.assert_allclose(2*k, stiffness, rtol=0, atol=1e-12)
    # Check the integer coefficients directly from the mesh geometry.
    coords = np.rint(8*points).astype(np.int64)
    np.testing.assert_array_equal(8*points, coords)
    local = coords[cells]
    edges = local[:,[2,0,1]]-local[:,[1,2,0]]
    jacobian = (edges[:,0,0]*edges[:,1,1]-edges[:,0,1]*edges[:,1,0])
    np.testing.assert_array_equal(abs(jacobian), 2)
    assembled = np.zeros((len(points),len(points)),dtype=np.int64)
    products = edges @ edges.transpose(0,2,1)
    assert np.all(products % 2 == 0)
    np.add.at(assembled, (cells[:,:,None],cells[:,None,:]),products//2)
    np.testing.assert_array_equal(stiffness, assembled[np.ix_(free,free)])

    augmented = np.column_stack((stiffness,load)) % prime
    for i in range(len(load)):
        j = i+np.flatnonzero(augmented[i:,i])[0]
        augmented[[i,j]] = augmented[[j,i]]
        augmented[i,i:] = augmented[i,i:]*pow(int(augmented[i,i]),-1,prime) % prime
        augmented[i+1:,i:] = (augmented[i+1:,i:]
                              - augmented[i+1:,i,None]*augmented[i,i:]) % prime
    sol = np.zeros(len(load),dtype=np.int64)
    for i in range(len(load)-1,-1,-1):
        sol[i] = (augmented[i,-1]-augmented[i,i+1:-1]@sol[i+1:]) % prime
    np.testing.assert_array_equal(stiffness@sol % prime, load % prime)
    return int((load@sol)*pow(192**2//2,-1,prime) % prime)


def gww_weights(root, which):
    vals, modes, meta, k, m = solve(root, f"gww{which+1}")
    tiles, perm, signs = propeller(which)
    points = np.array(meta["points"])
    triangles = np.array(meta["cells"])-1
    free = np.array(meta["free"])-1
    nodal = np.zeros((len(points), len(vals)))
    nodal[free] = modes
    p = points[triangles]
    a,b = p[:,1]-p[:,0], p[:,2]-p[:,0]
    area = np.abs(np.linalg.det(np.stack((a,b),axis=1)))/2
    centers = p.mean(axis=1)
    integrals = []
    interiors = None
    for i,(a,b,c) in enumerate(tiles):
        basis = np.column_stack((b-a,c-a))
        bary = (centers-a)@np.linalg.inv(basis).T
        mask = (bary.min(axis=1)>0)&(bary.sum(axis=1)<1)
        assert abs(area[mask].sum()-2)<1e-12
        integrals.append(area[mask]@nodal[triangles[mask]].mean(axis=1))
        if i == 0:
            bary = (points[free]-a)@np.linalg.inv(basis).T
            inside_tile = np.flatnonzero((bary.min(axis=1)>1e-9)&(bary.sum(axis=1)<1-1e-9))
            interiors = np.ix_(inside_tile, inside_tile)
    tile_eigs = eigh(k[interiors], m[interiors], eigvals_only=True)
    is_tile = np.min(abs(vals[:,None]-tile_eigs),axis=1)<1e-9
    integrals = np.asarray(integrals)
    return vals, integrals, is_tile, perm, signs, torsion_residue(k, points, triangles, free)


def collect(root, output):
    a,b = [gww_weights(root,i) for i in range(2)]
    n = incidence(a[3],b[3][:,[0,2,1]])
    for p1,p2 in zip(a[3].T,b[3][:,[0,2,1]].T,strict=True):
        np.testing.assert_array_equal(n[p2], n[:,p1])
    assert a[5] != b[5]
    assert np.array_equal(a[2],b[2])
    assert np.max(abs(a[0]-b[0]))<1e-9
    assert min(np.diff(a[0][:61]))>1e-9
    weights = [x[1].sum(axis=0)**2 for x in (a,b)]
    t = b[4][:,None]*(n/np.sqrt(2)+(1-3/np.sqrt(2))/7)*a[4]
    forward = t.sum(axis=0)
    backward = t.sum(axis=1)
    np.testing.assert_allclose(t.T@t,np.eye(7),atol=1e-14)
    for row, source in ((forward,a),(backward,b)):
        reduced = row*source[4]
        assert np.ptp(reduced[1:]) < 1e-14
        assert abs(abs(reduced[0]-reduced[1])-np.sqrt(8))<1e-14
    point_data = []
    for i in range(1,3):
        vals, vecs, meta, _, _ = solve(root,f"point{i}")
        points = np.asarray(meta["points"])[np.asarray(meta["free"])-1]
        j = np.argmin(np.linalg.norm(points-meta["point"],axis=1))
        assert np.linalg.norm(points[j]-meta["point"])<1e-10
        point_data.append({"lambda":vals[:60].tolist(),"weights":(vecs[j,:60]**2).tolist(),
                           "point":meta["point"]})
    result = {
        "gww": [{"lambda": x[0][:60].tolist(),"tile_mode":x[2][:60].tolist(),
                 "integrals":x[1][:,:60].tolist(),"weights":w[:60].tolist(),
                 "orientation":x[4].tolist(),"tiles":propeller(i)[0].tolist()}
                for i,(x,w) in enumerate(zip((a,b),weights,strict=True))],
        "incidence":n.tolist(),"column_sums": forward.tolist(),"row_sums": backward.tolist(),
        "homophonic":point_data,
        "torsion_modulo_65521": [a[5],b[5]],
    }
    output.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n",encoding="utf-8",newline="\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scratch",type=Path)
    parser.add_argument("--output",type=Path)
    args = parser.parse_args()
    if args.output:
        collect(args.scratch,args.output)
    else:
        prepare(args.scratch)
