#!/usr/bin/env python3
"""TRISTAN merged-grid maps, paSr pair jet (gamma0=15).
Python >=3.9, NumPy, Matplotlib. No writes to the input directory.
Default layout follows PSP_virtual_probe_PIC; physical calibration is provisional.
Magnetic arrows are projected correctly onto each selected plane.
Optional native-resolution head peak search and 3-D magnetic/current/density boxes.
Optional 1-D native spatial cuts and fixed/moving virtual-probe time series.
"""
import argparse
import bisect
import csv
import json
import math
import struct
import tempfile
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

POPS = {"ea": "lecs3D", "ej": "lecj3D", "pa": "ions3D", "pj": "ionj3D"}
DEFAULT = {
    "stored_shape": [1285, 797, 797], "marker_bytes": 4, "endian": "<",
    "field_centering": "yee_backward", "moment_kind": "number_flux",
    "moment_center_axes": [[], [], []], "B_scale": 1., "E_scale": 1.,
    "populations": {s: {"density_scale": 1., "moment_scale": 1.,
                        "charge": -1. if s[0] == "e" else 1.} for s in POPS},
    "units": {"B": "code units", "E": "code units",
              "density": "code units", "J": "provisional code units"},
    "snapshots": [{"suffix": f"{i:03d}", "time": 100*i} for i in range(1, 11)]
}
# Panel key, label, shared color normalization group, signed?
PANELS = [
    ("Bx", r"$B_x$", "B", True), ("By", r"$B_y$", "B", True),
    ("Bz", r"$B_z$", "B", True), ("Bmag", r"$|\mathbf{B}|$", "Bmag", False),
    ("Ex", r"$E_x$", "E", True), ("Ey", r"$E_y$", "E", True),
    ("Ez", r"$E_z$", "E", True), ("Emag", r"$|\mathbf{E}|$", "Emag", False),
    ("ne", r"$n_e$ (all electrons)", "density", False),
    ("np", r"$n_+$ (all positrons)", "density", False),
    ("ntot", r"$n_e+n_+$", "density_total", False),
    ("nj", r"$n_{ej}+n_{pj}$", "density_total", False),
    ("Jx", r"$J_x^*$", "J", True), ("Jy", r"$J_y^*$", "J", True),
    ("Jz", r"$J_z^*$", "J", True), ("Jmag", r"$|\mathbf{J}^*|$", "Jmag", False),
]

class Record:
    """Checked single logical Fortran record (GNU continuation subrecords supported)."""
    def __init__(self, path, marker, endian):
        self.path = Path(path)
        self.f = self.path.open("rb")
        self.segments, self.starts, self.n = [], [], 0
        fmt = endian + {4: "i", 8: "q"}[marker]
        size = self.path.stat().st_size
        try:
            while True:
                raw = self.f.read(marker)
                if len(raw) != marker:
                    raise ValueError("short record marker")
                lead = struct.unpack(fmt, raw)[0]
                n, off = abs(lead), self.f.tell()
                if n == 0 or off + n + marker > size:
                    raise ValueError("invalid record length")
                self.f.seek(n, 1)
                trail = struct.unpack(fmt, self.f.read(marker))[0]
                if abs(trail) != n or (trail < 0) != bool(self.segments):
                    raise ValueError("inconsistent continuation markers")
                self.starts.append(self.n)
                self.segments.append((off, n))
                self.n += n
                if lead >= 0:
                    break
            if self.f.tell() != size:
                raise ValueError("extra logical record or trailing bytes")
        except Exception:
            self.f.close()
            raise

    def __enter__(self):
        return self

    def __exit__(self, *args):
        self.f.close()

    def read(self, start, n):
        if start < 0 or n < 0 or start + n > self.n:
            raise ValueError("read outside logical record")
        out = bytearray()
        while n:
            i = bisect.bisect_right(self.starts, start) - 1
            off, length = self.segments[i]
            local = start - self.starts[i]
            take = min(n, length-local)
            self.f.seek(off+local)
            b = self.f.read(take)
            if len(b) != take:
                raise OSError("short payload read")
            out.extend(b)
            start += take
            n -= take
        return out


class Grid:
    """Component-major float32 arrays with x varying fastest within each array."""
    def __init__(self, rec, config, allowed):
        self.rec = rec
        self.shape = tuple(config["stored_shape"])
        self.ncell = math.prod(self.shape)
        self.dtype = np.dtype(config["endian"] + "f4")
        self.count, rem = divmod(rec.n, 4*self.ncell)
        if rem or self.count not in allowed:
            raise ValueError(f"unexpected payload: {self.count} arrays + {rem} bytes")

    def values(self, component, offset, count):
        if not 0 <= component < self.count or offset < 0 or offset+count > self.ncell:
            raise ValueError("out-of-bounds grid read")
        pos = 4*(component*self.ncell+offset)
        return np.frombuffer(self.rec.read(pos, 4*count), dtype=self.dtype)

    def raw_plane(self, component, plane, index):
        nx, ny, nz = self.shape
        # Return rows=vertical coordinate, columns=horizontal coordinate.
        if plane == "xy":
            return self.values(component, index*nx*ny, nx*ny).reshape(ny, nx).astype(np.float32)
        if plane == "xz":
            a = np.empty((nz, nx), np.float32)
            for z in range(nz):
                a[z] = self.values(component, nx*(index+ny*z), nx)
            return a
        if plane == "yz":
            # Read one xy slab at a time; avoids a full 3-D array in memory.
            a = np.empty((nz, ny), np.float32)
            for z in range(nz):
                slab = self.values(component, nx*ny*z, nx*ny).reshape(ny, nx)
                a[z] = slab[:, index]
            return a
        raise ValueError(f"unknown plane: {plane}")

    def plane(self, component, plane, index, average_axes=()):
        """Spatial backward collocation, never wraps edges; unavailable cells = NaN."""
        h, v = ("xyz".index(c) for c in plane)
        normal = 3-h-v
        a = self.raw_plane(component, plane, index)
        if normal in average_axes:
            if index == 0:
                return np.full_like(a, np.nan)
            a = 0.5*(a+self.raw_plane(component, plane, index-1))
        if h in average_axes:
            a[:, 1:] = 0.5*(a[:, 1:]+a[:, :-1])
            a[:, 0] = np.nan
        if v in average_axes:
            a[1:, :] = 0.5*(a[1:, :]+a[:-1, :])
            a[0, :] = np.nan
        a[~np.isfinite(a)] = np.nan
        return a


def norm3(a, b, c):
    return np.hypot(np.hypot(a, b), c)


def extract(folder, nst, plane, index, config):
    h, v = ("xyz".index(c) for c in plane)
    dims = (config["stored_shape"][v], config["stored_shape"][h])
    def empty():
        return np.full(dims, np.nan, dtype=np.float32)
    out, warnings = {}, []
    for family, basename in [("B", "bfield"), ("E", "efield")]:
        p = folder / f"{basename}_{nst:03d}"
        try:
            with Record(p, config["marker_bytes"], config["endian"]) as r:
                g = Grid(r, config, (3,))
                for i, c in enumerate("xyz"):
                    axes = ()
                    if config["field_centering"] == "yee_backward":
                        axes = (i,) if family == "E" else tuple(j for j in range(3) if j != i)
                    out[family+c] = g.plane(i, plane, index, axes)*config[family+"_scale"]
        except (OSError, ValueError, struct.error) as exc:
            warnings.append(f"{p.name}: {exc}")
            for c in "xyz":
                out[family+c] = empty()
        out[family+"mag"] = norm3(*(out[family+c] for c in "xyz"))

    densities, currents = {}, {}
    for s, basename in POPS.items():
        p = folder / f"{basename}_{nst:03d}"
        pars = config["populations"][s]
        try:
            with Record(p, config["marker_bytes"], config["endian"]) as r:
                g = Grid(r, config, (4, 5))
                n = g.plane(0, plane, index)*pars["density_scale"]
                negative = np.isfinite(n) & (n < 0)
                if negative.any():
                    warnings.append(f"{p.name}: {negative.sum()} negative densities masked")
                    n[negative] = np.nan
                densities[s] = n
                m = [g.plane(i+1, plane, index, config["moment_center_axes"][i])
                     * pars["moment_scale"] for i in range(3)]
                q = pars["charge"]
                currents[s] = [q*a for a in m] if config["moment_kind"] == "number_flux" else m
                # Diagnostic only; incompatibility may indicate incorrect units or moment layout.
                speed_flux = norm3(*m)
                if config["moment_kind"] == "signed_current":
                    speed_flux = speed_flux/abs(q)
                good = np.isfinite(n) & (n > 1e-8) & np.isfinite(speed_flux)
                bad = good & (speed_flux >= n)
                if bad.any():
                    warnings.append(f"{p.name}: {bad.sum()}/{good.sum()} cells have inferred |F|/n >= c; check moment scales/layout")
        except (OSError, ValueError, struct.error) as exc:
            warnings.append(f"{p.name}: {exc}")
            densities[s], currents[s] = empty(), [empty() for _ in range(3)]

    # Missing populations stay NaN; never silently substitute zero.
    out["ne"] = densities["ea"]+densities["ej"]
    out["np"] = densities["pa"]+densities["pj"]
    out["ntot"] = out["ne"]+out["np"]
    out["nj"] = densities["ej"]+densities["pj"]
    for i, c in enumerate("xyz"):
        out["J"+c] = sum((currents[s][i] for s in POPS))
    out["Jmag"] = norm3(*(out["J"+c] for c in "xyz"))
    for a in out.values():
        a[~np.isfinite(a)] = np.nan
    return out, warnings


def maxima(limits, data):
    for key, _, group, signed in PANELS:
        a = data[key]
        finite = np.isfinite(a)
        if finite.any():
            # Shared exact limits for B components, E components, J components
            # and corresponding density groups; independent magnitude scales.
            maximum = float(np.max(np.abs(a[finite]) if signed else a[finite]))
            limits[group] = max(limits.get(group, 0.), maximum)


def axis_info(plane, index, config):
    shape = config["stored_shape"]
    h, v = ("xyz".index(c) for c in plane)
    normal = "xyz"[3-h-v]
    extent = [-.5, shape[h]-.5, -.5, shape[v]-.5]
    return extent, f"{normal} index = {index}"


def unit(group, config):
    family = "density" if group.startswith("density") else group[0]
    return config["units"].get(family, "code units")


def draw(ax, a, title, group, signed, limits, extent):
    maximum = limits.get(group, 0.) or 1.
    palette = plt.get_cmap("RdBu_r" if signed else "viridis").copy()
    palette.set_bad("#d3d3d3")
    im = ax.imshow(a, origin="lower", extent=extent, interpolation="nearest",
                   aspect="equal", cmap=palette,
                   vmin=-maximum if signed else 0., vmax=maximum)
    ax.set_title(title, fontsize=10)
    if not np.isfinite(a).any():
        ax.text(.5, .5, "Missing / invalid", transform=ax.transAxes,
                ha="center", va="center", color="black",
                bbox={"facecolor": "white", "edgecolor": "none"})
    return im


def magnetic_overlay(ax, data, key, plane, limits, step):
    """Overlay in-plane B on the normal B and normal J component maps.

    Arrow lengths preserve relative in-plane amplitudes within one plane across
    all requested snapshots. No interpolation or per-snapshot normalization.
    """
    normal = next(c for c in "xyz" if c not in plane)
    if step <= 0 or key not in ("B"+normal, "J"+normal):
        return None
    if not np.isfinite(data[key]).any():
        return None
    reference = limits.get("B", 0.)
    if not np.isfinite(reference) or reference <= 0:
        return None
    # Horizontal component comes first; data rows are the vertical coordinate.
    u = data["B"+plane[0]]
    v = data["B"+plane[1]]
    rows = np.arange(0, u.shape[0], step)
    cols = np.arange(0, u.shape[1], step)
    xx, yy = np.meshgrid(cols, rows)
    u = u[np.ix_(rows, cols)] / reference
    v = v[np.ix_(rows, cols)] / reference
    good = np.isfinite(u) & np.isfinite(v) & (np.hypot(u,v) > 0)
    if not good.any():
        return None
    return ax.quiver(xx[good], yy[good], u[good], v[good],
                     angles="xy", scale_units="xy", scale=1/(0.65*step),
                     pivot="mid", color="black", edgecolor="white",
                     linewidth=.22, width=.0020, minlength=0, zorder=3)


def arrow_label(plane):
    return f"in-plane B arrows: B{plane[0]}, B{plane[1]}"


def render(data, config, nst, plane, index, limits, output, formats, dpi, quiver_step=40):
    extent, fixed = axis_info(plane, index, config)
    times = {int(s["suffix"]): s["time"] for s in config["snapshots"]}
    time = times.get(nst)
    note = "" if time is None else f" | nominal time = {time}"
    fig, axs = plt.subplots(4, 4, figsize=(19, 14), constrained_layout=True)
    for ax, (key, title, group, signed) in zip(axs.flat, PANELS):
        im = draw(ax, data[key], title, group, signed, limits, extent)
        if magnetic_overlay(ax, data, key, plane, limits, quiver_step) is not None:
            ax.set_title(title + "\n" + arrow_label(plane), fontsize=9)
        ax.set_xlabel(f"{plane[0]} (stored index)")
        ax.set_ylabel(f"{plane[1]} (stored index)")
        fig.colorbar(im, ax=ax, shrink=.77, pad=.025, label=unit(group, config))
    fig.suptitle(f"paSr pair jet | nst = {nst:03d}{note} | {plane.upper()}, {fixed}\n"
                 "*Current and density calibration provisional; gray = unavailable", fontsize=15)
    for fmt in formats:
        fig.savefig(output/f"paSr_{plane}_{index:04d}_nst_{nst:03d}.{fmt}", dpi=dpi)
    plt.close(fig)


def evolution(caches, config, plane, index, limits, output, formats, dpi, quiver_step=40):
    extent, fixed = axis_info(plane, index, config)
    for key, title, group, signed in PANELS:
        cols = min(5, len(caches))
        rows = math.ceil(len(caches)/cols)
        fig, axs = plt.subplots(rows, cols, figsize=(4.4*cols, 3.6*rows),
                                squeeze=False, constrained_layout=True)
        used = []
        for ax, (nst, file) in zip(axs.flat, caches):
            with np.load(file) as data:
                im = draw(ax, data[key], f"nst = {nst:03d}", group, signed, limits, extent)
                magnetic_overlay(ax, data, key, plane, limits, quiver_step)
            ax.set_xlabel(f"{plane[0]} index")
            ax.set_ylabel(f"{plane[1]} index")
            used.append(ax)
        for ax in list(axs.flat)[len(caches):]:
            ax.axis("off")
        fig.colorbar(im, ax=used, shrink=.7, label=unit(group, config))
        normal = next(c for c in "xyz" if c not in plane)
        extra = (" | " + arrow_label(plane)) if quiver_step > 0 and key in ("B"+normal, "J"+normal) else ""
        fig.suptitle(f"paSr | {title} | {plane.upper()}, {fixed} (provisional units){extra}")
        for fmt in formats:
            fig.savefig(output/f"evolution_{plane}_{index:04d}_{key}.{fmt}", dpi=dpi)
        plt.close(fig)


def config_check(c):
    if len(c["stored_shape"]) != 3 or any(type(n) is not int or n < 2 for n in c["stored_shape"]):
        raise ValueError("Invalid stored shape")
    if c["marker_bytes"] not in (4, 8) or c["endian"] not in ("<", ">"):
        raise ValueError("Invalid record format")
    if c["field_centering"] not in ("yee_backward", "collocated"):
        raise ValueError("Invalid field centering")
    if c["moment_kind"] not in ("number_flux", "signed_current"):
        raise ValueError("Invalid moment_kind")
    axes = c["moment_center_axes"]
    if len(axes) != 3 or any(len(set(a)) != len(a) or any(j not in (0,1,2) for j in a) for a in axes):
        raise ValueError("Invalid moment centering")
    for s in POPS:
        q = c["populations"][s]["charge"]
        if not np.isfinite(q) or q == 0 or (q < 0) != s.startswith("e"):
            raise ValueError(f"Invalid charge: {s}")
    scales = [c["B_scale"], c["E_scale"]] + [
        c["populations"][s][k] for s in POPS for k in ("moment_scale", "density_scale")]
    if any(not np.isfinite(a) or a <= 0 for a in scales):
        raise ValueError("Invalid scale")



# ------------------------- 3-D jet-head diagnostics -------------------------
# All bounds are zero-based stored indices, half-open, ordered x,y,z.
# Volumes returned as [z,y,x]. The native maximum scan is never subsampled.
def raw_box(g, component, bounds):
    (x0,x1),(y0,y1),(z0,z1) = bounds
    nx,ny,nz = g.shape
    if any(not 0 <= a < b <= n for (a,b),n in zip(bounds,g.shape)):
        raise ValueError("box outside stored grid")
    a = np.empty((z1-z0,y1-y0,x1-x0),np.float32)
    for iz,z in enumerate(range(z0,z1)):
        # Contiguous x-y strip; retain only the specified x interval.
        slab = g.values(component,nx*(y0+ny*z),nx*(y1-y0)).reshape(y1-y0,nx)
        a[iz] = slab[:,x0:x1]
    return a


def centered_box(g, component, bounds, average_axes=()):
    padded = [(max(0,a-int(i in average_axes)),b)
              for i,(a,b) in enumerate(bounds)]
    a = raw_box(g,component,padded)
    for i in average_axes:
        k=2-i  # physical x,y,z => NumPy z,y,x
        curr=[slice(None)]*3; prev=curr.copy(); first=curr.copy()
        curr[k]=slice(1,None); prev[k]=slice(None,-1); first[k]=0
        a[tuple(curr)]=0.5*(a[tuple(curr)]+a[tuple(prev)])
        a[tuple(first)]=np.nan
    crop=tuple(slice(bounds[i][0]-padded[i][0],None) for i in (2,1,0))
    a=a[crop].copy()
    a[~np.isfinite(a)]=np.nan
    return a


def magnetic_box(g,bounds,c):
    arrays=[]
    for i in range(3):
        axes=tuple(j for j in range(3) if j!=i) if c["field_centering"]=="yee_backward" else ()
        arrays.append(centered_box(g,i,bounds,axes)*c["B_scale"])
    return arrays


def cylinder_bounds(shape, center, radius, xlo, xhi):
    _,ny,nz=shape
    yc,zc=center
    return ((xlo,xhi),(max(0,yc-radius),min(ny,yc+radius+1)),
            (max(0,zc-radius),min(nz,zc+radius+1)))


def zchunks(bounds, chunk):
    xb,yb,(z0,z1)=bounds
    for z in range(z0,z1,chunk):
        yield (xb,yb,(z,min(z+chunk,z1)))


def radius_mask(bounds,center,radius):
    _,(y0,y1),(z0,z1)=bounds
    y=np.arange(y0,y1)[None,:]-center[0]
    z=np.arange(z0,z1)[:,None]-center[1]
    return z*z+y*y <= radius*radius


def density_front(folder,nst,c,args):
    """Furthest qualifying run of the cross-section-mean jet-electron density."""
    nx,ny,nz=c["stored_shape"]
    bounds=cylinder_bounds(c["stored_shape"],args.jet_center,args.head_radius,args.head_x_min,nx)
    width=nx-args.head_x_min
    total=np.zeros(width,np.float64)
    count=np.zeros(width,np.int64)
    expected=0
    path=folder/f"lecj3D_{nst:03d}"
    with Record(path,c["marker_bytes"],c["endian"]) as r:
        g=Grid(r,c,(4,5))
        for sub in zchunks(bounds,args.head_chunk):
            mask=radius_mask(sub,args.jet_center,args.head_radius)
            expected+=int(mask.sum())
            a=raw_box(g,0,sub)*c["populations"]["ej"]["density_scale"]
            valid=np.isfinite(a) & (a>=0) & mask[:,:,None]
            total+=np.sum(a,axis=(0,1),where=valid,dtype=np.float64)
            count+=np.count_nonzero(valid,axis=(0,1))
    profile=np.full(width,np.nan)
    good=count>=0.99*expected
    np.divide(total,count,out=profile,where=good&(count>0))
    if not np.isfinite(profile).any() or np.nanmax(profile)<=0:
        raise ValueError("No valid positive jet-electron density profile. Cannot infer head.")
    threshold=float(args.head_fraction*np.nanmax(profile))
    active=np.isfinite(profile)&(profile>=threshold)
    edges=np.diff(np.r_[False,active,False].astype(np.int8))
    starts=np.flatnonzero(edges==1); ends=np.flatnonzero(edges==-1)
    runs=[(int(s),int(e)) for s,e in zip(starts,ends) if e-s>=args.head_min_run]
    if not runs:
        raise ValueError("No qualifying contiguous jet-electron density run")
    head=args.head_x_min+runs[-1][1]-1
    x=np.arange(args.head_x_min,nx)
    return head,threshold,x,profile,count/expected


def head_peak(folder,nst,c,args,head):
    """Exact maximum of collocated |B| inside the specified cylindrical head ROI."""
    nx,ny,nz=c["stored_shape"]
    x0=max(args.head_x_min,head-args.head_before)
    x1=min(nx,head+args.head_after+1)
    bounds=cylinder_bounds(c["stored_shape"],args.jet_center,args.head_radius,x0,x1)
    best=-np.inf; location=None
    valid_cells=0; search_cells=0
    with Record(folder/f"bfield_{nst:03d}",c["marker_bytes"],c["endian"]) as r:
        g=Grid(r,c,(3,))
        for sub in zchunks(bounds,args.head_chunk):
            components=magnetic_box(g,sub,c)
            mag=norm3(*components)
            mask=radius_mask(sub,args.jet_center,args.head_radius)
            valid=np.isfinite(mag)&mask[:,:,None]
            search_cells+=int(mask.sum())*mag.shape[2]
            valid_cells+=int(valid.sum())
            if not valid.any():
                continue
            # Set only invalid/outside-cylinder points to -inf, keep native cells.
            mag[~valid]=-np.inf
            iz,iy,ix=np.unravel_index(int(mag.argmax()),mag.shape)
            value=float(mag[iz,iy,ix])
            if value>best:
                best=value
                location=(int(sub[0][0]+ix),int(sub[1][0]+iy),int(sub[2][0]+iz))
    if location is None:
        raise ValueError("No finite magnetic-field cells in the head region")
    if valid_cells != search_cells:
        print(f"  WARNING: {search_cells-valid_cells} missing/invalid cells in peak search",flush=True)
    return location,best,bounds,valid_cells,search_cells


def fixed_box_bounds(location,half_widths,shape):
    """Keep exactly 2*h+1 cells per axis; shift the box inward at an edge."""
    bounds=[]
    for v,h,n in zip(location,half_widths,shape):
        width=2*h+1
        if width>n:
            raise ValueError("Requested box larger than stored grid")
        lo=min(max(0,v-h),n-width)
        bounds.append((int(lo),int(lo+width)))
    return tuple(bounds)


def head_box_data(folder,nst,c,bounds):
    with Record(folder/f"bfield_{nst:03d}",c["marker_bytes"],c["endian"]) as r:
        g=Grid(r,c,(3,))
        bx,by,bz=magnetic_box(g,bounds,c)
    out={"Bx":bx,"By":by,"Bz":bz,"Bmag":norm3(bx,by,bz)}
    shape=bx.shape
    jx=np.zeros(shape,np.float32); densities={}; warnings=[]
    for s,basename in POPS.items():
        try:
            with Record(folder/f"{basename}_{nst:03d}",c["marker_bytes"],c["endian"]) as r:
                g=Grid(r,c,(4,5))
                pars=c["populations"][s]
                if s in ("ea","ej"):
                    n=centered_box(g,0,bounds)*pars["density_scale"]
                    neg=np.isfinite(n)&(n<0)
                    if neg.any():
                        warnings.append(f"{basename}: {int(neg.sum())} negative densities masked")
                        n[neg]=np.nan
                    densities[s]=n
                m=centered_box(g,1,bounds,c["moment_center_axes"][0])*pars["moment_scale"]
                if c["moment_kind"]=="number_flux":
                    m*=pars["charge"]
                jx+=m
        except (OSError,ValueError,struct.error) as exc:
            warnings.append(f"{basename}: {exc}")
            jx[:]=np.nan
            if s in ("ea","ej"):
                densities.setdefault(s,np.full(shape,np.nan,np.float32))
    out["Jx"]=jx
    out["ne"]=densities["ea"]+densities["ej"]
    out["nej"]=densities["ej"]
    for a in out.values():
        a[~np.isfinite(a)]=np.nan
    return out,warnings


HEAD_PANELS=(("Bmag",r"$|\mathbf{B}|$","B",False,"viridis"),
             ("Jx",r"$J_x^*$","J",True,"RdBu_r"),
             ("ne",r"$n_e=n_{ea}+n_{ej}$","density",False,"plasma"))


def finite_max(a,signed=False):
    valid=np.isfinite(a)
    if not valid.any():
        return None
    v=a[valid]
    return float(np.max(np.abs(v) if signed else v))


def finite_at(a,idx):
    v=float(a[idx])
    return v if np.isfinite(v) else None


def head_style(ax,bounds,peak):
    for (lo,hi),setter in zip(bounds,(ax.set_xlim,ax.set_ylim,ax.set_zlim)):
        setter(lo-.5,hi-.5)
    ax.set_box_aspect([b-a for a,b in bounds])
    ax.set_xlabel("x index",labelpad=4)
    ax.set_ylabel("y index",labelpad=4)
    ax.set_zlabel("z index",labelpad=4)
    ax.tick_params(labelsize=8)
    ax.view_init(elev=23,azim=-64)
    ax.scatter(*peak,s=45,c="black",edgecolor="white",linewidth=.9,
               marker="o",depthshade=False,zorder=20)


def draw_cuts(ax,volume,bounds,peak,norm,cmap,step):
    # The three cut planes intersect at the exact peak voxel. The display can
    # be decimated; always retain the endpoints and the peak index.
    coords=[]
    for (lo,hi),v in zip(bounds,peak):
        coords.append(np.unique(np.r_[np.arange(lo,hi,step),v,hi-1]).astype(int))
    x,y,z=coords
    ix=x-bounds[0][0]; iy=y-bounds[1][0]; iz=z-bounds[2][0]
    px,py,pz=[v-lo for v,(lo,hi) in zip(peak,bounds)]
    # Each row is a native-grid intersection, with dimensions z,y,x.
    X,Y=np.meshgrid(x,y)
    Z=np.full_like(X,peak[2]); A=volume[pz,:,:][np.ix_(iy,ix)]
    ax.plot_surface(X,Y,Z,facecolors=cmap(norm(np.ma.masked_invalid(A))),
                    rstride=1,cstride=1,shade=False,linewidth=0,antialiased=False,alpha=.84)
    X,Z=np.meshgrid(x,z)
    Y=np.full_like(X,peak[1]); A=volume[:,py,:][np.ix_(iz,ix)]
    ax.plot_surface(X,Y,Z,facecolors=cmap(norm(np.ma.masked_invalid(A))),
                    rstride=1,cstride=1,shade=False,linewidth=0,antialiased=False,alpha=.84)
    Y,Z=np.meshgrid(y,z)
    X=np.full_like(Y,peak[0]); A=volume[:,:,px][np.ix_(iz,iy)]
    ax.plot_surface(X,Y,Z,facecolors=cmap(norm(np.ma.masked_invalid(A))),
                    rstride=1,cstride=1,shade=False,linewidth=0,antialiased=False,alpha=.84)


def draw_cloud(ax,volume,bounds,norm,cmap,threshold,signed,limit):
    if threshold is None or threshold<=0:
        return 0,0
    metric=np.abs(volume) if signed else volume
    flat=np.flatnonzero(np.isfinite(volume)&(metric>=threshold))
    count=int(flat.size)
    if count>limit:
        # Deterministic selection ONLY for rendering; all voxels retained in NPZ.
        flat=flat[np.linspace(0,count-1,limit,dtype=np.int64)]
    if flat.size:
        z,y,x=np.unravel_index(flat,volume.shape)
        vals=volume[z,y,x]
        ax.scatter(x+bounds[0][0],y+bounds[1][0],z+bounds[2][0],
                   c=vals,norm=norm,cmap=cmap,s=3,alpha=.65,depthshade=False,
                   linewidths=0,rasterized=True)
    return count,int(flat.size)


def render_head(data,rec,global_limits,c,args,output,cloud=False):
    bounds=rec["box_bounds"]; peak=rec["peak_xyz"]; nst=rec["nst"]
    fig=plt.figure(figsize=(16,6.5),constrained_layout=True)
    rendering=[]
    for i,(key,title,group,signed,palette) in enumerate(HEAD_PANELS,1):
        ax=fig.add_subplot(1,3,i,projection="3d")
        maximum=global_limits.get(key,0.) or 1.
        norm=matplotlib.colors.Normalize(vmin=-maximum if signed else 0,vmax=maximum)
        cmap=plt.get_cmap(palette).copy(); cmap.set_bad("#bbbbbb")
        a=data[key]
        extra=""
        if np.isfinite(a).any():
            if cloud:
                ref=(global_limits.get(key) if args.box_threshold_mode=="global"
                     else finite_max(a,signed))
                threshold=args.box_threshold*ref if ref is not None else None
                count,shown=draw_cloud(ax,a,bounds,norm,cmap,threshold,signed,args.box_voxel_limit)
                value_label=("NA" if threshold is None else f"{threshold:.4g}")
                extra=f"\nthreshold={value_label}; {shown:,}/{count:,} voxels shown"
                rendering.append({"quantity":key,"threshold":threshold,
                                  "eligible_voxels":count,"displayed_voxels":shown})
            else:
                draw_cuts(ax,a,bounds,peak,norm,cmap,args.box_plot_step)
        else:
            extra="\nmissing / invalid"
        head_style(ax,bounds,peak)
        ax.set_title(title+extra,fontsize=10)
        sm=matplotlib.cm.ScalarMappable(norm=norm,cmap=cmap)
        fig.colorbar(sm,ax=ax,shrink=.53,pad=.02,label=unit(group,c))
    view="thresholded voxel view" if cloud else "orthogonal cuts through peak"
    fig.suptitle(f"paSr | nst={nst:03d} | {view}\n"
                 f"Density-based head x={rec['head_x']}; peak |B|={rec['Bpeak']:.6g} at {tuple(peak)} "
                 "(black marker; stored indices; provisional units)",fontsize=13)
    kind="voxels" if cloud else "cuts"
    for fmt in args.formats:
        fig.savefig(output/f"head_box_{kind}_nst_{nst:03d}.{fmt}",dpi=args.dpi)
    plt.close(fig)
    return rendering


def head_analysis(args,c,nsts,output,make_boxes=True):
    """Process all snapshots, persist native boxes, then render with shared scales."""
    output.mkdir()
    summary=[]; global_limits={}; files=[]
    for nst in nsts:
        print(f"Finding density-defined jet head and native magnetic peak: nst={nst:03d}",flush=True)
        rec={"nst":nst,"status":"OK","warnings":[]}
        try:
            if args.head_x is None:
                head,threshold,x,prof,coverage=density_front(args.folder,nst,c,args)
                np.savetxt(output/f"head_density_profile_nst_{nst:03d}.csv",
                           np.column_stack((x,prof,coverage)),
                           delimiter=",",header="x_index,jet_electron_mean,valid_fraction",
                           comments="")
                rec.update(head_method="density_profile",head_threshold=threshold)
                if np.any(coverage<.99):
                    rec["warnings"].append("Some axial profile slices have <99% valid density cells")
            else:
                head=args.head_x
                rec.update(head_method="manual_override",head_threshold=None)
            rec["head_x"]=head
            if head>=c["stored_shape"][0]-1:
                rec["warnings"].append("Head reaches downstream grid boundary; front may be truncated")
            peak,value,roi,valid,total=head_peak(args.folder,nst,c,args,head)
            rec.update(peak_xyz=peak,Bpeak=value,search_bounds=roi,
                       valid_search_cells=valid,search_cells=total)
            radial=math.hypot(peak[1]-args.jet_center[0],peak[2]-args.jet_center[1])
            if peak[0] in (roi[0][0],roi[0][1]-1) or radial>=args.head_radius-1:
                rec["warnings"].append("Peak on/near a search boundary; expand search region and retest")
            if valid!=total:
                rec["warnings"].append("Peak search has invalid cells; reported peak is maximum over valid cells only")
            if make_boxes:
                bounds=fixed_box_bounds(peak,args.box_half_width,c["stored_shape"])
                rec["box_bounds"]=bounds
                if any(v-lo!=h for v,(lo,hi),h in zip(peak,bounds,args.box_half_width)):
                    rec["warnings"].append("Fixed-size box shifted inward near stored-grid edge")
                data,warnings=head_box_data(args.folder,nst,c,bounds)
                rec["warnings"].extend(warnings)
                pidx=tuple(peak[i]-bounds[i][0] for i in (2,1,0))
                check=finite_at(data["Bmag"],pidx)
                if check is None or not np.isclose(check,value,rtol=1e-6,atol=1e-7):
                    raise ValueError("Extracted box fails native peak consistency check")
                rec["Jx_at_Bpeak"]=finite_at(data["Jx"],pidx)
                rec["ne_at_Bpeak"]=finite_at(data["ne"],pidx)
                rec["box_Bmax"]=finite_max(data["Bmag"])
                rec["box_absJx_max"]=finite_max(data["Jx"],True)
                rec["box_ne_max"]=finite_max(data["ne"])
                if rec["box_Bmax"]>value+1e-6*max(1.,abs(value)):
                    rec["warnings"].append("Box contains stronger |B| outside the head search ROI; center remains the ROI peak")
                if not np.isfinite(data["Jx"]).all() or not np.isfinite(data["ne"]).all():
                    rec["status"]="PARTIAL"
                for key,_,_,signed,_ in HEAD_PANELS:
                    maximum=finite_max(data[key],signed)
                    if maximum is not None:
                        global_limits[key]=max(global_limits.get(key,0.),maximum)
                file=output/f"head_box_nst_{nst:03d}.npz"
                # Native arrays have shape (z,y,x); coordinates are explicit.
                np.savez(file,**data,x_index=np.arange(*bounds[0]),y_index=np.arange(*bounds[1]),
                         z_index=np.arange(*bounds[2]),peak_xyz=np.array(peak),head_x=np.array(head))
                files.append((rec,file))
                del data
            print(f"  head x={head}; |B|max={value:.6g} at {peak}",flush=True)
        except (OSError,ValueError,struct.error) as exc:
            rec["status"]="FAILED"
            rec["warnings"].append(str(exc))
            print(f"  ERROR: {exc}",flush=True)
        summary.append(rec)
        for message in rec["warnings"]:
            print(f"  WARNING: {message}",flush=True)
    for rec,file in files:
        print(f"Rendering 3-D box: nst={rec['nst']:03d}",flush=True)
        with np.load(file) as data:
            render_head(data,rec,global_limits,c,args,output,cloud=False)
            if not args.no_box_voxels:
                rec["voxel_rendering"]=render_head(data,rec,global_limits,c,args,output,cloud=True)
    # One flat summary CSV plus detailed provenance and native arrays.
    fields=["nst","status","head_method","head_x","head_threshold","x_peak","y_peak","z_peak",
            "Bpeak","Jx_at_Bpeak","ne_at_Bpeak","box_Bmax","box_absJx_max","box_ne_max",
            "valid_search_cells","search_cells","search_bounds","box_bounds","warnings"]
    with (output/"jet_head_peaks.csv").open("w",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=fields,extrasaction="ignore")
        writer.writeheader()
        for rec in summary:
            row=dict(rec)
            if "peak_xyz" in row:
                row.update(zip(("x_peak","y_peak","z_peak"),row["peak_xyz"]))
            for key in ("search_bounds","box_bounds","warnings"):
                if key in row:
                    row[key]=json.dumps(row[key])
            writer.writerow(row)
    result={"head_definition":"Last cell in furthest contiguous qualifying run of mean n_ej inside a fixed transverse cylinder; threshold = fraction times max valid axial mean. No nominal head fallback.",
            "peak_definition":"Maximum native-cell collocated |B| over valid cells in cylindrical head ROI.",
            "box_definition":"Fixed-size native box around ROI peak, shifted only at boundary." if make_boxes else "Box extraction disabled; head peak tracking only.",
            "center_indices_yz":args.jet_center,"head_radius":args.head_radius,
            "head_fraction":args.head_fraction,"head_min_run":args.head_min_run,
            "head_x_min":args.head_x_min,"head_before":args.head_before,"head_after":args.head_after,
            "box_half_width":args.box_half_width,"plot_step":args.box_plot_step,
            "voxel_threshold_fraction":args.box_threshold,"voxel_threshold_mode":args.box_threshold_mode,
            "voxel_limit":args.box_voxel_limit,"global_color_maxima":global_limits,"snapshots":summary,
            "units_note":"Stored-cell coordinates; default center and calibration provisional. Current obtained from configured signed current or number flux; no independent Fortran-writer validation."}
    (output/"head_provenance.json").write_text(json.dumps(result,indent=2,allow_nan=False))
    if make_boxes and not files:
        print("ERROR: no valid head boxes generated. See jet_head_peaks.csv.",flush=True)
    return result


# ------------------------------ 1-D diagnostics ----------------------------
PROFILE_KEYS=[p[0] for p in PANELS]+["nea","nej","npa","npj"]
PROFILE_GROUPS=(
    ("B", [("Bx",r"$B_x$"),("By",r"$B_y$"),("Bz",r"$B_z$"),("Bmag",r"$|\mathbf{B}|$")],True),
    ("E", [("Ex",r"$E_x$"),("Ey",r"$E_y$"),("Ez",r"$E_z$"),("Emag",r"$|\mathbf{E}|$")],True),
    ("density",[("ne",r"$n_e$"),("np",r"$n_+$"),("ntot",r"$n_{\mathrm{total}}$"),("nj",r"$n_{\mathrm{jet}}$")],False),
    ("J",[("Jx",r"$J_x$"),("Jy",r"$J_y$"),("Jz",r"$J_z$"),("Jmag",r"$|\mathbf{J}|$")],True),
)


def line_bounds(shape,axis,point,half_width=None):
    """One native line, stored indices; no interpolation or averaging beyond configured Yee centering."""
    j="xyz".index(axis)
    if any(not 0<=v<n for v,n in zip(point,shape)):
        raise ValueError("Line anchor outside grid")
    bounds=[(v,v+1) for v in point]
    if half_width is None:
        bounds[j]=(0,shape[j])
    else:
        bounds[j]=(max(0,point[j]-half_width),min(shape[j],point[j]+half_width+1))
    return tuple(bounds)


def extract_profile(folder,nst,c,bounds):
    """Read a 1-D line or one voxel. Preserve NaNs for missing/corrupt populations."""
    length=math.prod(b-a for a,b in bounds)
    def empty(): return np.full(length,np.nan,np.float32)
    out={}; warnings=[]
    for family,basename in (("B","bfield"),("E","efield")):
        try:
            with Record(folder/f"{basename}_{nst:03d}",c["marker_bytes"],c["endian"]) as r:
                g=Grid(r,c,(3,))
                values={}
                for i,axis in enumerate("xyz"):
                    axes=()
                    if c["field_centering"]=="yee_backward":
                        axes=(i,) if family=="E" else tuple(j for j in range(3) if j!=i)
                    values[family+axis]=centered_box(g,i,bounds,axes).reshape(-1)*c[family+"_scale"]
                out.update(values)
        except (OSError,ValueError,struct.error) as exc:
            warnings.append(f"{basename}: {exc}")
            out.update({family+axis:empty() for axis in "xyz"})
        out[family+"mag"]=norm3(*(out[family+a] for a in "xyz"))
    dens={}; current={}
    for s,basename in POPS.items():
        try:
            with Record(folder/f"{basename}_{nst:03d}",c["marker_bytes"],c["endian"]) as r:
                g=Grid(r,c,(4,5)); pars=c["populations"][s]
                n=centered_box(g,0,bounds).reshape(-1)*pars["density_scale"]
                neg=np.isfinite(n)&(n<0)
                if neg.any():
                    warnings.append(f"{basename}: {int(neg.sum())} negative density samples masked")
                    n[neg]=np.nan
                dens[s]=n
                m=[centered_box(g,i+1,bounds,c["moment_center_axes"][i]).reshape(-1)*pars["moment_scale"] for i in range(3)]
                q=pars["charge"]
                current[s]=[q*a for a in m] if c["moment_kind"]=="number_flux" else m
                flux=norm3(*m)
                if c["moment_kind"]=="signed_current":
                    flux=flux/abs(q)
                valid=np.isfinite(n)&(n>1e-8)&np.isfinite(flux)
                bad=valid&(flux>=n)
                if bad.any():
                    warnings.append(f"{basename}: {int(bad.sum())}/{int(valid.sum())} samples with inferred |F|/n >= c; check weights/scales")
        except (OSError,ValueError,struct.error) as exc:
            warnings.append(f"{basename}: {exc}")
            dens[s]=empty(); current[s]=[empty() for _ in range(3)]
    out.update(nea=dens["ea"],nej=dens["ej"],npa=dens["pa"],npj=dens["pj"])
    out["ne"]=dens["ea"]+dens["ej"]
    out["np"]=dens["pa"]+dens["pj"]
    out["ntot"]=out["ne"]+out["np"]
    out["nj"]=dens["ej"]+dens["pj"]
    for i,axis in enumerate("xyz"):
        out["J"+axis]=sum(current[s][i] for s in POPS)
    out["Jmag"]=norm3(*(out["J"+axis] for axis in "xyz"))
    for a in out.values():
        a[~np.isfinite(a)]=np.nan
    return out,warnings


def profile_coordinates(bounds):
    return tuple(np.arange(a,b,dtype=np.int64) for a,b in bounds)


def write_line_csv(path,bounds,axis,data):
    coords=profile_coordinates(bounds)
    length=len(data["Bx"])
    columns=[np.repeat(a,length) if len(a)==1 else a for a in coords]
    np.savetxt(path,np.column_stack(columns+[data[k] for k in PROFILE_KEYS]),
               delimiter=",",header="x_index,y_index,z_index,"+",".join(PROFILE_KEYS),
               comments="",fmt=["%d"]*3+["%.9g"]*len(PROFILE_KEYS))


def line_maxima(limits,data):
    for family,keys,signed in PROFILE_GROUPS:
        for key,label in keys:
            value=finite_max(np.asarray(data[key]),signed)
            if value is not None:
                limits[family]=max(limits.get(family,0.),value)


def draw_profile(coord,data,c,limits,title,xlabel,out,args,markers=(),time_series=False):
    fig,axes=plt.subplots(4,1,figsize=(12,10),sharex=True,constrained_layout=True)
    colors=["#b83239","#286bb3","#168363","#202020"]
    for ax,(family,keys,signed) in zip(axes,PROFILE_GROUPS):
        for i,(key,label) in enumerate(keys):
            ax.plot(coord,data[key],color=colors[i],linewidth=1.1 if i<3 else 1.45,
                    linestyle="-" if i<3 else "--",
                    marker="o" if time_series else None,markersize=3,label=label)
        if signed:
            ax.axhline(0,color="#999999",linewidth=.6)
        maximum=limits.get(family,0.) or 1.
        ax.set_ylim(-1.06*maximum if signed else 0,1.06*maximum)
        ax.set_ylabel(unit(family,c))
        ax.grid(alpha=.20)
        if not any(np.isfinite(data[key]).any() for key,_ in keys):
            ax.text(.5,.5,"Missing / invalid",transform=ax.transAxes,ha="center",va="center")
        for value,label,color in markers:
            if coord.min()<=value<=coord.max():
                ax.axvline(value,color=color,linestyle=":",linewidth=1,label=label if ax is axes[0] else None)
        ax.legend(loc="upper right",ncol=3,fontsize=8,framealpha=.9)
    if len(coord)>1 and coord[-1]>coord[0]:
        axes[-1].set_xlim(coord[0],coord[-1])
    axes[-1].set_xlabel(xlabel)
    fig.suptitle(title+"\nStored coordinates and provisional code units",fontsize=13)
    for fmt in args.formats:
        fig.savefig(out.with_suffix("."+fmt),dpi=args.dpi)
    plt.close(fig)


def probe_sample(folder,nst,c,point):
    bounds=tuple((int(v),int(v)+1) for v in point)
    data,warnings=extract_profile(folder,nst,c,bounds)
    return {k:float(data[k][0]) for k in PROFILE_KEYS},warnings


def write_probe_csv(path,rows):
    fields=["nst","nominal_time","x_index","y_index","z_index"]+PROFILE_KEYS
    with path.open("w",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=fields,extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def profiles_analysis(args,c,nsts,head_result,output):
    """Native spatial lines + fixed and peak-following time series."""
    output.mkdir()
    spatial=output/"spatial"; spatial.mkdir()
    temporal=output/"time_series"; temporal.mkdir()
    heads={r["nst"]:r for r in head_result["snapshots"]} if head_result else {}
    times={int(s["suffix"]):s["time"] for s in c["snapshots"]}
    yc,zc=args.jet_center
    limits={}; pending=[]; flags={}; probes={}
    if args.probe:
        for point in args.probe:
            xyz=tuple(int(v) for v in point.split(":"))
            probes["fixed_"+"_".join(map(str,xyz))]=xyz
    else:
        proposed={"fixed_core_x350":(350,yc,zc),"fixed_core_x700":(700,yc,zc),
                  "fixed_shear_x700":(700,yc+90,zc)}
        probes={name:p for name,p in proposed.items()
                if all(0<=v<n for v,n in zip(p,c["stored_shape"]))}
    series={name:[] for name in probes}
    series["moving_Bpeak"]=[]
    for nst in nsts:
        print(f"Extracting native 1-D profiles: nst={nst:03d}",flush=True)
        rec=heads.get(nst,{})
        peak=rec.get("peak_xyz")
        specs=[("x_axis","x",(0,yc,zc),None)]
        if peak is not None:
            specs += [(f"{axis}_Bpeak",axis,tuple(peak),args.line_half_width) for axis in "xyz"]
        else:
            flags[f"{nst:03d}/peak_lines"]=["Head peak unavailable: peak-crossing lines skipped"]
        for name,axis,point,width in specs:
            bounds=line_bounds(c["stored_shape"],axis,point,width)
            data,warnings=extract_profile(args.folder,nst,c,bounds)
            flags[f"{nst:03d}/{name}"]=warnings
            write_line_csv(spatial/f"{name}_nst_{nst:03d}.csv",bounds,axis,data)
            coord=np.arange(*bounds["xyz".index(axis)])
            line_maxima(limits.setdefault(name,{}),data)
            pending.append((name,axis,nst,point,coord,data,rec))
        positions={**probes,"moving_Bpeak":tuple(peak) if peak is not None else None}
        for name,point in positions.items():
            row={"nst":nst,"nominal_time":times.get(nst,float("nan"))}
            if point is None:
                row.update(x_index=float("nan"),y_index=float("nan"),z_index=float("nan"))
                row.update({k:float("nan") for k in PROFILE_KEYS})
                flags[f"{nst:03d}/{name}"]=["Head peak unavailable"]
            else:
                row.update(zip(("x_index","y_index","z_index"),point))
                measured,warnings=probe_sample(args.folder,nst,c,point)
                row.update(measured)
                flags[f"{nst:03d}/{name}"]=warnings
                if name=="moving_Bpeak":
                    b=measured["Bmag"]
                    if not np.isfinite(b) or not np.isclose(b,rec["Bpeak"],rtol=1e-6,atol=1e-7):
                        flags[f"{nst:03d}/{name}"].append("Peak point differs from magnetic ROI maximum; investigate layout/centering")
            series[name].append(row)
    for name,axis,nst,point,coord,data,rec in pending:
        markers=[]
        peak=rec.get("peak_xyz")
        if axis=="x" and rec.get("head_x") is not None:
            markers.append((rec["head_x"],"density head","#e18e20"))
        if peak is not None:
            label="head B peak" if name.endswith("_Bpeak") else "head peak x projection"
            markers.append((peak["xyz".index(axis)],label,"#7b459f"))
        fixed=", ".join(f"{a}={point[i]}" for i,a in enumerate("xyz") if a!=axis)
        draw_profile(coord,data,c,limits[name],
                     f"paSr | nst={nst:03d} | {name}, {fixed}",
                     f"{axis} (stored index)",spatial/f"{name}_nst_{nst:03d}",args,markers=markers)
    for name,rows in series.items():
        write_probe_csv(temporal/f"{name}.csv",rows)
        data={k:np.array([r.get(k,np.nan) for r in rows],float) for k in PROFILE_KEYS}
        time=np.array([r["nominal_time"] for r in rows],float)
        if not np.isfinite(time).all() or (len(time)>1 and np.any(np.diff(time)<=0)):
            time=np.array([r["nst"] for r in rows],float)
            label="Snapshot nst"
        else:
            label="Nominal saved time (normalization unverified)"
        lim={}; line_maxima(lim,data)
        title=(f"paSr | {name} | changing peak locations; not a fixed probe"
               if name=="moving_Bpeak" else f"paSr | {name} | fixed stored position {probes[name]}")
        draw_profile(time,data,c,lim,title,label,temporal/name,args,time_series=True)
    result={"description":"Native 1-D cuts, fixed-probe time series, and separately labeled moving magnetic-peak series. Time lines connect saved outputs only.",
            "spatial_lines":["x_axis at fixed jet center","x_Bpeak","y_Bpeak","z_Bpeak"],
            "jet_center_yz":args.jet_center,"peak_line_half_width":args.line_half_width,
            "fixed_probes":probes,"snapshots":nsts,"group_maxima_by_spatial_line":limits,
            "flags":flags,"current_note":"Moment-derived current, provisional calibration; missing populations never replaced by zero."}
    (output/"profile_provenance.json").write_text(json.dumps(result,indent=2,allow_nan=False))
    return result

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--folder", type=Path, default=Path("/scratch/09804/ramchandra58088/3DdatapaSr"))
    p.add_argument("--out", type=Path, default=Path("paSr_snapshot_plots"))
    p.add_argument("--nst", nargs="+", type=int, default=list(range(1,11)))
    p.add_argument("--plane", action="append", metavar="XZ:380",
                   help="Repeat for multiple planes, e.g. --plane xz:380 --plane yz:800")
    p.add_argument("--config", type=Path, help="Optional existing probe config or provenance JSON")
    p.add_argument("--formats", nargs="+", choices=["png", "pdf"], default=["png"])
    p.add_argument("--dpi", type=int, default=180)
    p.add_argument("--evolution", action="store_true", help="Also save 10-snapshot montage per quantity")
    p.add_argument("--quiver-step", type=int, default=40,
                   help="Magnetic arrow spacing in stored cells; 0 disables arrows")
    p.add_argument("--head-box", action="store_true", help="Also generate 3-D peak-centered jet-head boxes")
    p.add_argument("--head-only", action="store_true", help="Generate 3-D head boxes only")
    p.add_argument("--jet-center", nargs=2,type=int,default=[380,380],metavar=("Y","Z"))
    p.add_argument("--head-radius",type=int,default=150,help="Transverse cylindrical search radius (stored cells)")
    p.add_argument("--head-x-min",type=int,default=102,help="Ignore cells before this raw x index")
    p.add_argument("--head-fraction",type=float,default=.05,help="Density front threshold relative to max axial mean n_ej")
    p.add_argument("--head-min-run",type=int,default=5,help="Minimum contiguous above-threshold axial run")
    p.add_argument("--head-before",type=int,default=100,help="Search cells behind density head")
    p.add_argument("--head-after",type=int,default=50,help="Search cells ahead of density head")
    p.add_argument("--head-x",type=int,help="Optional manually measured head x index, for one snapshot only")
    p.add_argument("--head-chunk",type=int,default=12,help="Native z slab depth for low-memory peak search")
    p.add_argument("--box-half-width",nargs=3,type=int,default=[50,50,50],metavar=("HX","HY","HZ"))
    p.add_argument("--box-plot-step",type=int,default=2,help="Display stride for 3-D cuts only; native search unchanged")
    p.add_argument("--box-threshold",type=float,default=.5,help="Threshold fraction for 3-D voxel view")
    p.add_argument("--box-threshold-mode",choices=["local","global"],default="local")
    p.add_argument("--box-voxel-limit",type=int,default=25000)
    p.add_argument("--no-box-voxels",action="store_true",help="Skip optional thresholded volume point rendering")
    p.add_argument("--profiles",action="store_true",help="Also generate 1-D spatial lines and time series")
    p.add_argument("--profiles-only",action="store_true",help="Only 1-D plots and head peak tracking, no 2-D/3-D render")
    p.add_argument("--all",action="store_true",help="Generate 2-D maps, 3-D head boxes and 1-D profiles")
    p.add_argument("--line-half-width",type=int,help="Limit Bpeak-centered lines to +/- this many cells; default full grid")
    p.add_argument("--probe",action="append",metavar="X:Y:Z",help="Fixed virtual probe position; repeat to override defaults")
    args = p.parse_args()
    if args.profiles_only and (args.head_only or args.head_box or args.all):
        p.error("--profiles-only cannot be combined with head-box or all modes")
    if args.all and args.head_only:
        p.error("--all cannot be combined with --head-only")
    if args.all:
        args.head_box=True; args.profiles=True
    if args.profiles_only:
        args.profiles=True
    if args.line_half_width is not None and args.line_half_width<1:
        p.error("line-half-width must be positive")
    if args.quiver_step < 0 or args.dpi <= 0:
        p.error("quiver-step must be nonnegative and dpi positive")
    c = DEFAULT
    if args.config:
        supplied = json.loads(args.config.read_text())
        supplied = supplied.get("config", supplied)
        c = {**DEFAULT, **supplied}
    config_check(c)
    if not args.folder.is_dir():
        p.error(f"Input folder not found: {args.folder}")
    nsts = sorted(set(args.nst))
    if any(n < 1 or n > 10 for n in nsts):
        p.error("nst must be in 1..10")
    if args.head_only or args.head_box or args.profiles:
        nx,ny,nz=c["stored_shape"]
        if not (0<=args.jet_center[0]<ny and 0<=args.jet_center[1]<nz):
            p.error("Jet center must be inside the stored grid")
        if not (0<args.head_fraction<=1 and 0<args.box_threshold<=1):
            p.error("Threshold fractions must be in (0, 1]")
        if min(args.head_radius,args.head_min_run,args.head_chunk,args.box_plot_step,args.box_voxel_limit)<=0:
            p.error("Radius, minimum run, chunk, plot step and voxel limit must be positive")
        if min(args.head_before,args.head_after)<0 or not 0<=args.head_x_min<nx:
            p.error("Invalid head search window")
        if (args.head_box or args.head_only) and any(h<1 or 2*h+1>n for h,n in zip(args.box_half_width,c["stored_shape"])):
            p.error("Box half widths must be positive and fit the grid")
        if args.head_x is not None and (len(nsts)!=1 or not args.head_x_min<=args.head_x<nx):
            p.error("Manual head x requires one snapshot and a valid stored index")
    if args.probe:
        for value in args.probe:
            try:
                point=tuple(int(v) for v in value.split(":"))
                if len(point)!=3 or any(not 0<=v<n for v,n in zip(point,c["stored_shape"])):
                    raise ValueError()
            except ValueError:
                p.error(f"Invalid probe {value}; use zero-based X:Y:Z")
    planes = []
    for item in ([] if args.head_only or args.profiles_only else (args.plane or ["xz:380"])):
        try:
            plane, value = item.lower().split(":")
            index = int(value)
            if plane not in ("xy", "xz", "yz"):
                raise ValueError()
            normal = "xyz".index(next(j for j in "xyz" if j not in plane))
            if not 0 <= index < c["stored_shape"][normal]:
                raise ValueError()
        except ValueError:
            p.error(f"Invalid plane: {item}; use e.g. xz:380")
        if (plane, index) not in planes:
            planes.append((plane, index))
    args.out.mkdir(parents=True, exist_ok=False)
    provenance = {"input": str(args.folder.resolve()), "config": c, "nst": nsts,
                  "calibration": "Exploratory; coordinate, time, centering and moment scales require writer verification.",
                  "quiver_step": args.quiver_step,
                  "quiver": "Projected B on normal B and J maps; arrows scaled by common B-component maximum per plane across requested snapshots.",
                  "planes": {}}
    if args.head_only:
        planes=[]
    for plane, index in planes:
        tag = f"{plane}:{index}"
        limits, cache_paths, flags = {}, [], {}
        # Temporary slice cache: no second read of multi-GB raw fields.
        with tempfile.TemporaryDirectory(prefix=".slice_cache_", dir=args.out) as td:
            for nst in nsts:
                print(f"Reading {tag}, nst={nst:03d}", flush=True)
                data, warnings = extract(args.folder, nst, plane, index, c)
                flags[f"{nst:03d}"] = warnings
                for warning in warnings:
                    print(f"  WARNING: {warning}", flush=True)
                maxima(limits, data)
                path = Path(td)/f"{nst:03d}.npz"
                np.savez(path, **data)
                cache_paths.append((nst, path))
                del data
            provenance["planes"][tag] = {"group_maxima": limits, "warnings": flags}
            (args.out/"provenance.json").write_text(json.dumps(provenance, indent=2))
            if not limits:
                print(f"WARNING: no valid arrays for {tag}", flush=True)
            for nst, path in cache_paths:
                print(f"Plotting {tag}, nst={nst:03d}", flush=True)
                with np.load(path) as data:
                    render(data, c, nst, plane, index, limits, args.out, args.formats, args.dpi, args.quiver_step)
            if args.evolution:
                evolution(cache_paths, c, plane, index, limits, args.out, args.formats, args.dpi, args.quiver_step)
    result=None
    if args.head_box or args.head_only or args.profiles:
        make_boxes=args.head_box or args.head_only
        head_dir="head_3D" if make_boxes else "head_tracking"
        result=head_analysis(args,c,nsts,args.out/head_dir,make_boxes=make_boxes)
        provenance["head_tracking"]=f"{head_dir}/head_provenance.json"
        (args.out/"provenance.json").write_text(json.dumps(provenance,indent=2))
    if args.profiles:
        profiles_analysis(args,c,nsts,result,args.out/"profiles_1D")
        provenance["profiles_1D"]="profiles_1D/profile_provenance.json"
        (args.out/"provenance.json").write_text(json.dumps(provenance,indent=2))
    if result is not None and all(r["status"]=="FAILED" for r in result["snapshots"]):
        print("WARNING: no valid head peaks; peak-dependent diagnostics are unavailable",flush=True)
        if not args.profiles:
            raise SystemExit(1)
    print(f"Finished: {args.out.resolve()}", flush=True)


if __name__ == "__main__":
    main()
