#!/usr/bin/env python3
"""Generate a 2-D axisymmetric local-O + Cartesian-transition body-fitted
mesh for the Wang Sec. 3.1 fixed-sphere flow-past-a-sphere case.

Topology:
  1) local circular O-annulus: 1 <= r/a <= 4
  2) smooth circle-to-half-square transition: r=4 to |x|/a,y/a <= 8
  3) Cartesian far field: x/a=[-72,88], y/a=[0,40]

The sphere remains an exact analytic boundary after usrdat2 remaps the
GLL points.  This file writes the correct element topology/connectivity
before Nek5000 calls SETRZER/chk_axis.

This generator writes the Wang-domain body-fitted baseline directly.
No large-domain topology is generated and later compressed.
"""
from __future__ import annotations

import math
import struct
from collections import Counter, defaultdict
from pathlib import Path

CASE_BOX = Path("set.box")
OUT = Path("set.re2")
CFG = Path("LOCALOC_CFG")

# Mesh architecture.  NTH/NRO are also checked against set.box.
NTH = 12
NRO = 8
NRT = 5
RLOC = 4.0
BOXH = 8.0
QRAD = 1.20

# Circle -> square transition fractions.
S_TRANS = (0.0, 0.12, 0.28, 0.48, 0.72, 1.0)

# Cartesian far-field breakpoints.
XR = (8, 10.9333333333333, 14.1030033663458, 17.5280515884517, 21.2290536490989, 25.228242964014, 29.5496442803197, 34.2192180029044, 39.2650161490699, 44.7173508683419, 50.6089765398066, 56.9752865409095, 63.8545258697835, 71.2880208984152, 79.32042763687, 88)
XL = (-72, -65.056342109496, -58.6304167187321, -52.6836206958268, -47.1802292327276, -42.0871812318452, -37.3738806946735, -33.012012919256, -28.9753744023235, -25.2397154242558, -21.7825943712112, -18.5832429192792, -15.6224412707614, -12.8824026930767, -10.3466666666667, -8)
YT = (8, 9.10769230769231, 10.3532778208806, 11.7539224402306, 13.3289289965387, 15.1000032705861, 17.0915531289847, 19.3310248985248, 21.8492816147284, 24.6810283574021, 27.8652905349023, 31.445951708537, 35.4723583690716, 40)
EPS = 1.0e-12


def _data_lines(path: Path):
    out = []
    for raw in path.read_text().splitlines():
        s = raw.strip()
        if not s or s.startswith("#"):
            continue
        out.append(s)
    return out


def read_box(path: Path):
    lines = _data_lines(path)
    try:
        ib = next(i for i, s in enumerate(lines) if s.lower() == "box")
    except StopIteration as exc:
        raise SystemExit("FATAL: set.box has no Box section") from exc

    ne = lines[ib + 1].replace(",", " ").split()
    xr = lines[ib + 2].replace(",", " ").split()
    yr = lines[ib + 3].replace(",", " ").split()
    bc = [x.strip() for x in lines[ib + 4].split(",")]

    nth = abs(int(ne[0]))
    nro = abs(int(ne[1]))
    xmin, xmax = float(xr[0]), float(xr[1])
    ymin, ymax = float(yr[0]), float(yr[1])

    if nth != NTH or nro != NRO:
        raise SystemExit(
            f"FATAL: set.box expects NTH={NTH}, NRO={NRO}; got {nth},{nro}"
        )
    if abs(xmin-(-72)) > 1.0e-12 or abs(xmax-(88)) > 1.0e-12:
        raise SystemExit("FATAL: expected x/a=[-72,88]")
    if abs(ymin) > 1.0e-12 or abs(ymax-(40)) > 1.0e-12:
        raise SystemExit("FATAL: expected r/a=[0,40]")
    if bc[:4] != ["v", "O", "A", "v"]:
        raise SystemExit("FATAL: expected outer BC line v,O,A,v")
    return -xmin, ymax


def signed_area(pts):
    return 0.5 * sum(
        x1 * y2 - x2 * y1
        for (x1, y1), (x2, y2) in zip(pts, pts[1:] + pts[:1])
    )


def polar(th, rr):
    x = rr * math.cos(th)
    y = rr * math.sin(th)
    if abs(x) < 1.0e-14:
        x = 0.0
    if abs(y) < 1.0e-14:
        y = 0.0
    return x, y


def square_point(th):
    """Piecewise-linear half-square perimeter point associated with theta."""
    p4 = math.pi / 4.0
    p34 = 3.0 * math.pi / 4.0
    if abs(th) < 1.0e-14:
        return BOXH, 0.0
    if abs(th - p4) < 1.0e-14:
        return BOXH, BOXH
    if abs(th - math.pi / 2.0) < 1.0e-14:
        return 0.0, BOXH
    if abs(th - p34) < 1.0e-14:
        return -BOXH, BOXH
    if abs(th - math.pi) < 1.0e-14:
        return -BOXH, 0.0
    if th < p4:
        return BOXH, BOXH * math.tan(th)
    if th < p34:
        return BOXH * math.cos(th) / math.sin(th), BOXH
    return -BOXH, -BOXH * math.tan(th)


def local_o_radii():
    dr0 = (RLOC - 1.0) * (QRAD - 1.0) / (QRAD ** NRO - 1.0)
    rb = [1.0]
    for m in range(NRO):
        rb.append(rb[-1] + dr0 * QRAD ** m)
    rb[-1] = RLOC
    return rb


def side_y():
    return [square_point(j * math.pi / NTH)[1]
            for j in range(NTH // 4 + 1)]


def top_x():
    # Ascending x coordinates.  Side-block coordinates are included so
    # that the top block is exactly conformal with left/right blocks.
    xl = list(XL)
    mid = sorted(square_point(j * math.pi / NTH)[0]
                 for j in range(NTH // 4, 3 * NTH // 4 + 1))
    raw = xl[:-1] + mid + list(XR[1:])
    out = []
    for x in raw:
        if not out or abs(x - out[-1]) > 1.0e-12:
            out.append(x)
    return out


def add_elem(mesh, bcs, meta, pts, tag, bcfaces=()):
    eg = len(mesh) + 1
    ar = signed_area(pts)
    if ar <= 0.0:
        raise SystemExit(f"FATAL: element {eg} non-positive area {ar}")
    mesh.append(pts)
    meta.append((eg,) + tuple(tag))
    for face, cb in bcfaces:
        bcs.append((eg, face, cb, 0.0, 0.0))


def make_mesh():
    mesh, bcs, meta = [], [], []
    rb = local_o_radii()
    thb = [j * math.pi / NTH for j in range(NTH + 1)]

    # 1) Local O-annulus.
    for it in range(1, NTH + 1):
        th0, th1 = thb[it - 1], thb[it]
        for ir in range(1, NRO + 1):
            r0, r1 = rb[ir - 1], rb[ir]
            bc = []
            if it < NTH:
                pts = [
                    polar(th0, r0), polar(th0, r1),
                    polar(th1, r1), polar(th1, r0)
                ]
                if it == 1:
                    bc.append((1, "A  "))
                if ir == 1:
                    bc.append((4, "W  "))
            else:
                # Reverse both local directions so the theta=pi axis is
                # local face 1, as required by Nek5000 axisymmetry.
                pts = [
                    polar(th1, r1), polar(th1, r0),
                    polar(th0, r0), polar(th0, r1)
                ]
                bc.append((1, "A  "))
                if ir == 1:
                    bc.append((2, "W  "))
            add_elem(mesh, bcs, meta, pts, ("O", it, ir), bc)

    # 2) Circle-to-half-square transition.
    # Each outer edge is linearly parameterized between square points.
    # Therefore its high-order GLL points match the Cartesian block face
    # exactly, not just at the corners.
    for it in range(1, NTH + 1):
        th0, th1 = thb[it - 1], thb[it]
        c0, c1 = polar(th0, RLOC), polar(th1, RLOC)
        q0, q1 = square_point(th0), square_point(th1)
        for jr in range(1, NRT + 1):
            s0, s1 = S_TRANS[jr - 1], S_TRANS[jr]

            def pt(u, s):
                th = th0 + u * (th1 - th0)
                cc = polar(th, RLOC)
                qq = ((1.0-u)*q0[0] + u*q1[0],
                      (1.0-u)*q0[1] + u*q1[1])
                return ((1.0-s)*cc[0] + s*qq[0],
                        (1.0-s)*cc[1] + s*qq[1])

            bc = []
            if it < NTH:
                pts = [pt(0.0, s0), pt(0.0, s1),
                       pt(1.0, s1), pt(1.0, s0)]
                if it == 1:
                    bc.append((1, "A  "))
            else:
                pts = [pt(1.0, s1), pt(1.0, s0),
                       pt(0.0, s0), pt(0.0, s1)]
                bc.append((1, "A  "))
            add_elem(mesh, bcs, meta, pts, ("T", it, jr), bc)

    ys = side_y()
    xr = list(XR)
    xl = list(XL)

    # 3a) Right lower Cartesian block.
    for ix in range(len(xr) - 1):
        for iy in range(len(ys) - 1):
            x0, x1 = xr[ix], xr[ix + 1]
            y0, y1 = ys[iy], ys[iy + 1]
            bc = []
            if iy == 0:
                bc.append((1, "A  "))
            if ix == len(xr) - 2:
                bc.append((2, "O  "))
            pts = [(x0,y0),(x1,y0),(x1,y1),(x0,y1)]
            add_elem(mesh,bcs,meta,pts,("R",ix+1,iy+1),bc)

    # 3b) Left lower Cartesian block.
    for ix in range(len(xl) - 1):
        for iy in range(len(ys) - 1):
            x0, x1 = xl[ix], xl[ix + 1]
            y0, y1 = ys[iy], ys[iy + 1]
            bc = []
            if iy == 0:
                bc.append((1, "A  "))
            if ix == 0:
                bc.append((4, "v  "))
            pts = [(x0,y0),(x1,y0),(x1,y1),(x0,y1)]
            add_elem(mesh,bcs,meta,pts,("L",ix+1,iy+1),bc)

    # 3c) Top Cartesian block.
    xt = top_x()
    yt = list(YT)
    for ix in range(len(xt) - 1):
        for iy in range(len(yt) - 1):
            x0, x1 = xt[ix], xt[ix + 1]
            y0, y1 = yt[iy], yt[iy + 1]
            bc = []
            if iy == len(yt) - 2:
                bc.append((3, "v  "))
            if ix == 0:
                bc.append((4, "v  "))
            if ix == len(xt) - 2:
                bc.append((2, "O  "))
            pts = [(x0,y0),(x1,y0),(x1,y1),(x0,y1)]
            add_elem(mesh,bcs,meta,pts,("TOP",ix+1,iy+1),bc)

    return mesh, bcs, meta


def edge_key(a, b):
    aa = (round(a[0], 11), round(a[1], 11))
    bb = (round(b[0], 11), round(b[1], 11))
    return tuple(sorted((aa, bb)))


def topology_audit(mesh, bcs):
    owners = defaultdict(list)
    for eg, pts in enumerate(mesh, 1):
        edges = [(pts[0],pts[1]),(pts[1],pts[2]),
                 (pts[2],pts[3]),(pts[3],pts[0])]
        for face, (a,b) in enumerate(edges, 1):
            owners[edge_key(a,b)].append((eg,face))

    bad_mult = [(k,v) for k,v in owners.items() if len(v) not in (1,2)]
    if bad_mult:
        raise SystemExit(f"FATAL: invalid edge multiplicity {bad_mult[:5]}")

    boundary = {v[0] for v in owners.values() if len(v) == 1}
    bcset = {(eg,face) for eg,face,*_ in bcs}
    if boundary != bcset:
        raise SystemExit(
            f"FATAL: boundary/BC mismatch: missing={boundary-bcset}, "
            f"extra={bcset-boundary}"
        )

    counts = Counter(cb for _,_,cb,_,_ in bcs)
    expected = Counter({"A  ":56, "W  ":12, "O  ":16, "v  ":52})
    if counts != expected:
        raise SystemExit(f"FATAL: BC counts {counts} != {expected}")

    if any(face != 1 for _,face,cb,_,_ in bcs if cb == "A  "):
        raise SystemExit("FATAL: Nek5000 requires A on local face 1")


def transition_jacobian_audit():
    """Dense sample of the analytic high-order transition map."""
    thb = [j * math.pi / NTH for j in range(NTH + 1)]
    minj = 1.0e300
    for it in range(1,NTH+1):
        th0,th1 = thb[it-1],thb[it]
        q0,q1 = square_point(th0),square_point(th1)

        def pos(u,s):
            th = th0 + u*(th1-th0)
            c = polar(th,RLOC)
            q = ((1-u)*q0[0]+u*q1[0],
                 (1-u)*q0[1]+u*q1[1])
            return ((1-s)*c[0]+s*q[0],
                    (1-s)*c[1]+s*q[1])

        h = 1.0e-6
        for u in [i/20 for i in range(21)]:
            for s in [i/20 for i in range(21)]:
                # one-sided near endpoints, centered otherwise
                um=max(0.0,u-h); up=min(1.0,u+h)
                sm=max(0.0,s-h); sp=min(1.0,s+h)
                pu0=pos(um,s); pu1=pos(up,s)
                ps0=pos(u,sm); ps1=pos(u,sp)
                du=((pu1[0]-pu0[0])/(up-um),
                    (pu1[1]-pu0[1])/(up-um))
                ds=((ps1[0]-ps0[0])/(sp-sm),
                    (ps1[1]-ps0[1])/(sp-sm))
                det = ds[0]*du[1] - du[0]*ds[1]
                minj=min(minj,det)
    if minj <= 0.0:
        raise SystemExit(f"FATAL: transition map Jmin={minj}")
    return minj


def write_re2(path, mesh, bcs):
    nel = len(mesh)
    hdr = f"#v002 {nel:8d}{2:3d}{nel:9d} hdr".ljust(80)
    with path.open("wb") as f:
        f.write(hdr.encode("ascii"))
        f.write(struct.pack("<f",6.54321))
        for pts in mesh:
            xs=[p[0] for p in pts]
            ys=[p[1] for p in pts]
            f.write(struct.pack("<9d",0.0,*xs,*ys))
        f.write(struct.pack("<d",0.0))  # curved-side records
        f.write(struct.pack("<d",float(len(bcs))))
        for eg,face,cb,b1,b2 in bcs:
            f.write(struct.pack("<7d",float(eg),float(face),
                                b1,b2,0.0,0.0,0.0))
            f.write(cb.encode("ascii")+b" "*5)


def write_cfg(path, nel):
    txt = f"""c  Auto-generated by generate_set_re2.py
      integer lc_nth,lc_nro,lc_nrt,lc_nxside,lc_nyside
      integer lc_nxtop,lc_nytop,lc_nel
      parameter (lc_nth={NTH},lc_nro={NRO},lc_nrt={NRT})
      parameter (lc_nxside=15,lc_nyside=3)
      parameter (lc_nxtop=36,lc_nytop=13)
      parameter (lc_nel={nel})
      real lc_rloc,lc_box,lc_qrad,lc_xhalf,lc_ytop
      parameter (lc_rloc={RLOC:.1f},lc_box={BOXH:.1f})
      parameter (lc_qrad={QRAD:.2f})
      parameter (lc_xhalf=88,lc_ytop=40)
"""
    path.write_text(txt)


def write_layout(path, mesh, meta):
    with path.open("w") as f:
        f.write("# eg block i j x1 y1 x2 y2 x3 y3 x4 y4\n")
        for (eg,*tag),pts in zip(meta,mesh):
            flat=" ".join(f"{v:.15e}" for p in pts for v in p)
            t=" ".join(str(x) for x in tag)
            f.write(f"{eg} {t} {flat}\n")


def main():
    read_box(CASE_BOX)
    mesh,bcs,meta=make_mesh()
    topology_audit(mesh,bcs)
    jmin=transition_jacobian_audit()
    write_re2(OUT,mesh,bcs)
    write_cfg(CFG,len(mesh))
    write_layout(Path("localOcart_mesh_layout.dat"),mesh,meta)

    counts=Counter(cb for _,_,cb,_,_ in bcs)
    amin=min(signed_area(p) for p in mesh)
    rb=local_o_radii()
    print("Local-O + Cartesian mesh generation: PASS")
    print(f"nel={len(mesh)}")
    print(f"local O: NTH={NTH}, NRO={NRO}, r/a=1..{RLOC:g}")
    print(f"first O-layer thickness/a={rb[1]-rb[0]:.12g}")
    print(f"transition: NRT={NRT}, circle r/a={RLOC:g} -> half-square {BOXH:g}")
    print("Cartesian far field: x/a=[-72,88], y/a=[0,40]")
    print(f"BC counts: {dict(counts)}")
    print(f"minimum corner polygon area={amin:.12g}")
    print(f"sampled transition-map Jmin={jmin:.12g}")
    print("all internal corner edges paired exactly: PASS")
    print("all A boundaries on local face 1: PASS")


if __name__ == "__main__":
    main()
