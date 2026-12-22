#!/usr/bin/env python3
"""Hand-cranked model of the US 3,597,918 positive-locking Geneva.
Writes print-oriented STLs to ./stl. Units: mm.
Needs: numpy shapely manifold3d trimesh matplotlib
Axes: driver axle at the origin, wheel axle at (C, 0), z toward the viewer."""
import math, os
import numpy as np, trimesh
import manifold3d as m3
from shapely import affinity as A
from shapely.geometry import LineString, Point, Polygon, box
from shapely.geometry.polygon import orient
from shapely.ops import unary_union

# ---- Main dimensions ----
C = 64.0               # center distance
N = 5
R = 0.82 * C           # pin orbit
PIN_R = 3.0
RD = 0.63 * C          # locking disc
STAR_R = 0.60 * C
CLR = 0.30             # pin/notch and disc/polygon clearance (raise if tight)
RELIEF = 0.50          # clearance in the disc relief
BORE = 0.20            # radial running clearance on axles
KEY = 0.15             # crank-to-hub fit, per side
PILOT, THRU = 1.35, 1.75   # M3 self-tapping / clearance hole radii

# ---- Layers (z) ----
PLATE_T = 6.0
Z_BOSS = 1.5
Z_DISC = 6.4           # top of locking disc
Z_POLY = 7.0           # polygon top = star bottom
Z_STAR = 12.0
Z_ARM0, Z_ARM1 = 12.8, 19.8
Z_PIN = 7.6            # tip of the drive pin
POST_D, POST_W, POST_H = 5.0, 4.0, 4.0   # axle radii: driver, wheel, handle
TOP_D, TOP_W = Z_ARM1 + 0.3, Z_STAR + 0.3
CAP_T = 3.0
HANDLE_X, KNOB_L = -40.0, 30.0
RIB_Y, FOOT_Y, FOOT_X = -85.0, -101.0, (-27.0, 93.0)

beta = math.pi / N
deg = math.pi / 180
circ = lambda x, y, r, n=64: Point(x, y).buffer(r, n)

# ---- Kinematics and 2D profiles ----
r_entry = C * math.cos(beta) - math.sqrt(R**2 - (C * math.sin(beta))**2)
TE = math.asin(r_entry * math.sin(beta) / R)      # half indexing angle

def wheel_angle(t):
    """Ideal wheel angle for driver angle t in (-pi, pi]; 0 = mid-step."""
    if abs(t) < TE:
        return -math.atan2(R * math.sin(t), C - R * math.cos(t))
    return -math.copysign(beta, t)

def to_wheel(x, y, wh):
    x -= C
    c, s = math.cos(-wh), math.sin(-wh)
    return x * c - y * s, x * s + y * c

def profiles():
    # Star 310: a disc minus the path the pin takes through it
    ts = np.concatenate([np.linspace(-80 * deg, -TE, 150), np.linspace(-TE, TE, 161)[1:-1], np.linspace(TE, 80 * deg, 150)])
    path = LineString([to_wheel(R * math.cos(t), R * math.sin(t), wheel_angle(t)) for t in ts])
    channel = path.buffer(PIN_R + CLR, 24)
    star = circ(0, 0, STAR_R, 128)
    for k in range(N):
        star = star.difference(A.rotate(channel, 72 * k, origin=(0, 0)))
    star = max(star.geoms, key=lambda g: g.area) if star.geom_type != "Polygon" else star
    star = star.buffer(-0.5, 16).buffer(0.5, 16)       # round outside corners
    # Polygon 312: curved edges that seat on disc 302
    poly = circ(0, 0, 0.60 * C, 128)
    for k in range(N):
        a = math.pi + beta + 2 * beta * k
        poly = poly.difference(circ(C * math.cos(a), C * math.sin(a), RD + CLR, 256))
    if poly.geom_type != "Polygon":
        poly = max(poly.geoms, key=lambda g: g.area)
    poly = poly.buffer(-0.6, 16).buffer(0.6, 16)
    # Disc 302 with relief 303: cut by the polygon swinging past
    sweep = []
    for t in np.linspace(-TE, TE, 121):
        p = A.translate(A.rotate(poly, wheel_angle(t), origin=(0, 0), use_radians=True), C, 0)
        sweep.append(A.rotate(p, -t, origin=(0, 0), use_radians=True))
    disc = circ(0, 0, RD, 256).difference(unary_union(sweep).buffer(RELIEF, 16))
    disc = max(disc.geoms, key=lambda g: g.area) if disc.geom_type != "Polygon" else disc
    disc = disc.buffer(-0.5, 16).buffer(0.5, 16)
    return tuple(g.simplify(0.01) for g in (star, poly, disc))

# ---- Solid helpers ----
def solid(shape, z0, z1):
    polys = [shape] if shape.geom_type == "Polygon" else [g for g in shape.geoms if g.geom_type == "Polygon"]
    rings = [np.array(r.coords)[:-1] for p in map(orient, polys) for r in [p.exterior, *p.interiors]]
    return m3.Manifold.extrude(m3.CrossSection(rings), z1 - z0).translate([0, 0, z0])

cyl = lambda x, y, r, z0, z1, r2=None: m3.Manifold.cylinder(z1 - z0, r, r if r2 is None else r2, 96).translate([x, y, z0])

def text(s, size, x=0, y=0, rot=0):
    from matplotlib.textpath import TextPath
    from matplotlib.font_manager import FontProperties
    shape = Polygon()
    for ring in TextPath((0, 0), s, size=size, prop=FontProperties(family="DejaVu Sans", weight="bold")).to_polygons():
        if len(ring) > 3:
            shape = shape.symmetric_difference(Polygon(ring).buffer(0))
    a, b, c, d = shape.bounds
    return A.translate(A.rotate(A.translate(shape, -(a + c) / 2, -(b + d) / 2), rot, origin=(0, 0)), x, y)

def d_shape(r, flat):
    return circ(0, 0, r).intersection(box(-flat, -r - 1, r + 1, r + 1))

# ---- Parts, in assembled position (wheel parts centered on their own axis) ----
def parts():
    star2, poly2, disc2 = profiles()
    P = {}
    spoke = [math.pi + beta + 2 * beta * k for k in range(N)]
    pegs = [(17 * math.cos(a), 17 * math.sin(a)) for a in spoke]

    star = solid(star2, Z_POLY, Z_STAR) - cyl(0, 0, POST_W + BORE, 0, 30)
    for x, y in pegs:
        star -= cyl(x, y, 2.15, Z_POLY - 1, Z_POLY + 3.2)
    # Mid-step pose has a notch at 180 deg. At rest a spoke sits at the +36 deg pointer.
    for k in range(N):
        a = -72.0 * k                                  # numbers climb clockwise
        x, y = 31.5 * math.cos(a * deg), 31.5 * math.sin(a * deg)
        star -= solid(text(str(k + 1), 10, x, y, a - 36), Z_STAR - 0.8, Z_STAR + 1)
    P["wheel_star_310"] = star

    poly = solid(poly2, Z_BOSS, Z_POLY) - cyl(0, 0, POST_W + BORE, 0, 30)
    for x, y in pegs:
        poly += cyl(x, y, 2.0, Z_POLY - 1, Z_POLY + 2.4) + cyl(x, y, 2.0, Z_POLY + 2.4, Z_POLY + 2.8, 1.6)
    P["wheel_polygon_312"] = poly

    P["driver_disc_302"] = (solid(disc2, Z_BOSS, Z_DISC) + cyl(0, 0, 11.5, Z_DISC, Z_ARM0)
                            + solid(d_shape(10, 7.8), Z_ARM0, Z_ARM1 - 0.2) - cyl(0, 0, POST_D + BORE, 0, 30))

    hub = circ(0, 0, 15)
    arm2 = hub.union(unary_union([hub.buffer(-5), circ(R, 0, 4.6)]).convex_hull).union(unary_union([hub.buffer(-5), circ(HANDLE_X, 0, 10)]).convex_hull)
    arm = solid(arm2, Z_ARM0, Z_ARM1) - solid(d_shape(10 + KEY, 7.8 + KEY), 0, 30)
    arm += cyl(R, 0, PIN_R, Z_PIN + 0.4, Z_ARM0 + 1) + cyl(R, 0, PIN_R - 0.4, Z_PIN, Z_PIN + 0.4, PIN_R)
    arm -= cyl(HANDLE_X, 0, POST_H + BORE, 0, 30) + cyl(HANDLE_X, 0, 7.2, 0, Z_ARM0 + 2.4)
    P["crank_arm_300_pin_301"] = arm

    zt = Z_ARM1 + 0.2 + KNOB_L + 0.3
    P["handle_spindle"] = (cyl(HANDLE_X, 0, 7.0, Z_ARM0 + 0.1, Z_ARM0 + 2.3) + cyl(HANDLE_X, 0, POST_H, Z_ARM0 + 2.3, zt)
                           - cyl(HANDLE_X, 0, PILOT, zt - 16, zt + 1))
    z0 = Z_ARM1 + 0.2
    P["handle_knob"] = (cyl(HANDLE_X, 0, 7.5, z0, z0 + 2, 9) + cyl(HANDLE_X, 0, 9, z0 + 2, z0 + KNOB_L - 2)
                        + cyl(HANDLE_X, 0, 9, z0 + KNOB_L - 2, z0 + KNOB_L, 7.5) - cyl(HANDLE_X, 0, POST_H + 0.25, 0, 90))

    P["cap_driver"] = cyl(0, 0, 13, TOP_D, TOP_D + CAP_T) - cyl(0, 0, THRU, 0, 90)
    P["cap_wheel"] = cyl(C, 0, 5.3, TOP_W, TOP_W + CAP_T) - cyl(C, 0, THRU, 0, 90)
    P["cap_handle"] = cyl(HANDLE_X, 0, 7.0, zt, zt + CAP_T) - cyl(HANDLE_X, 0, THRU, 0, 90)

    fx0, fx1 = FOOT_X
    body = unary_union([circ(0, 0, 44), circ(C, 0, 48), box(fx0, RIB_Y, fx1, RIB_Y + 1)]).convex_hull
    plate = solid(body.union(box(fx0, FOOT_Y, fx1, RIB_Y + 1)), -PLATE_T, 0)
    plate += cyl(0, 0, 8, -1, Z_BOSS) + cyl(0, 0, POST_D, -1, TOP_D) + cyl(C, 0, 7, -1, Z_BOSS) + cyl(C, 0, POST_W, -1, TOP_W)
    plate -= cyl(0, 0, PILOT, TOP_D - 17, TOP_D + 1) + cyl(C, 0, PILOT, TOP_W - 15, TOP_W + 1)
    ptr = Polygon([(40, 0), (46.5, 4), (46.5, -4)])
    plate += solid(A.translate(A.rotate(ptr, 36, origin=(0, 0)), C, 0), -1, Z_STAR)
    cx = (fx0 + fx1) / 2
    for x in (cx - 42, cx + 42):
        plate -= cyl(x, -93, PILOT, -20, 20)
    P["stand_plate"] = plate

    by = FOOT_Y - 0.3                                  # top of base
    bx = lambda x0, x1, y0, y1, z0, z1: solid(box(x0, y0, x1, y1), z0, z1)
    base = bx(cx - 78, cx + 78, by - 6, by, -45, 65) + bx(fx0 - 6, fx1 + 6, by - 1, RIB_Y, -13, 7)
    base -= bx(fx0 - 0.3, fx1 + 0.3, by, RIB_Y + 1, -PLATE_T - 0.2, 0.2)
    for x in (cx - 42, cx + 42):
        base -= cyl(x, -93, THRU, -20, -PLATE_T) + cyl(x, -93, PILOT, -PLATE_T, 5)
    for x in (cx - 70, cx + 70):                       # optional bench screws
        for z in (-37, 57):
            base -= m3.Manifold.cylinder(20, 2.3, 2.3, 48).rotate([90, 0, 0]).translate([x, by + 5, z])
    label = solid(text("US PATENT 3,597,918", 9.5), -0.8, 1).rotate([-90, 0, 0]).translate([cx, by, 34])
    P["stand_base"] = base - label
    return P

# Rotation that puts each part on the bed without supports
FLIP = {"crank_arm_300_pin_301": [180, 0, 0], "stand_base": [90, 0, 0]}

def mesh(m):
    g = m.to_mesh()
    return trimesh.Trimesh(np.asarray(g.vert_properties)[:, :3], np.asarray(g.tri_verts), process=True)

def pose(P, t):
    """Assembled parts with the crank at angle t."""
    out = {}
    for n, m in P.items():
        if n.startswith("wheel_"):
            m = m.rotate([0, 0, wheel_angle(t) / deg]).translate([C, 0, 0])
        elif n.startswith(("driver", "crank", "handle", "cap_driver", "cap_handle")):
            m = m.rotate([0, 0, t / deg])
        out[n] = m
    return out

if __name__ == "__main__":
    here = os.path.join(os.path.dirname(os.path.abspath(__file__)), "stl")
    os.makedirs(here, exist_ok=True)
    for name, m in parts().items():
        t = mesh(m.rotate(FLIP.get(name, [0, 0, 0])))
        t.apply_translation([-t.bounds[:, 0].mean(), -t.bounds[:, 1].mean(), -t.bounds[0, 2]])
        t.export(os.path.join(here, name + ".stl"))
        print(f"{name:24s} {'x'.join(f'{v:.1f}' for v in t.extents):>20s} mm  watertight={t.is_watertight} bodies={t.body_count} {t.volume/1000:.1f} cm3")
