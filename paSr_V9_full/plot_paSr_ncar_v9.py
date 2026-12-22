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


# ------------------------ NCAR-style high-resolution V5 -----------------------
# Source: dByBxz18fMXr.f, dBtByz18MF.f, vJxBl18LLaN.f
# in pagenirc09/Fortran_Python_dig. Original code and reader retained above.
# The following uses Matplotlib contours and open-line magnetic arrows, not
# the native NCAR renderer; RGB tables and contour-band convention match.
import itertools
import shutil
import sys
from matplotlib.colors import ListedColormap, BoundaryNorm
from matplotlib.collections import LineCollection
from matplotlib.cm import ScalarMappable
from scipy.ndimage import map_coordinates

NCAR_XZ = np.array([
    (0,0,0),(0,.50,.63),(0,.62,.80),(0,.75,1),(.25,1,1),
    (.50,1,1),(.70,1,1),(1,.90,.55),(1,.80,.23),(1,.70,.18),
    (1,.60,.12),(1,.40,.12),(1,0,0),(.75,.12,.38)])
NCAR_YZ = np.array([
    (0,0,0),(0,.5,.63),(0,.75,1),(.25,1,1),(.5,1,1),
    (.7,1,1),(.85,1,1),(1,1,.85),(1,.9,.55),(1,.83,.25),
    (1,.5,.12),(.75,.25,.25),(.75,.12,.38),(1,0,0)])
NCAR_POS = np.array([
    (0,0,1),(0,.5,1),(0,1,1),(0,1,.6),(0,1,0),(.2,1,0),
    (.5,1,0),(.75,1,0),(1,1,0),(1,.8,0),(1,.55,.25),
    (1,.38,0),(1,.2,0),(1,0,0)])
V5_FIELDS = {k:(label,group,signed) for k,label,group,signed in PANELS}
V5_FIELDS.update({"nej":(r"$n_{ej}$ (jet electrons)","density",False)})
V5_LABELS = {"ne":r"$n_e=n_{ea}+n_{ej}$", "Jx":r"$J_x^*$",
             "Bmag":r"$|\mathbf{B}|$"}

def ncar_palette(plane, signed):
    rgb = (NCAR_YZ if plane=="yz" else NCAR_XZ) if signed else NCAR_POS
    cmap = ListedColormap(rgb, name="NCAR_"+plane+("_signed" if signed else "_positive"))
    cmap.set_bad("white")
    return cmap

def ncar_range(a,signed):
    f=a[np.isfinite(a)]
    if not f.size:
        return None
    lo,hi=float(f.min()),float(f.max())
    if signed:
        hi=max(abs(lo),abs(hi),1e-12); lo=-hi
    elif lo==hi:
        hi=lo+max(abs(lo)*1e-6,1e-12)
    return lo,hi

def ncar_levels(limits, cmap):
    levels=np.linspace(*limits,15)
    return levels,BoundaryNorm(levels,cmap.N,clip=True)

def ncar_colorbar(fig,ax,cmap,norm,levels,label):
    sm=ScalarMappable(norm=norm,cmap=cmap); sm.set_array([])
    cb=fig.colorbar(sm,ax=ax,orientation="horizontal",fraction=.10,pad=.12,
                    aspect=35,boundaries=levels,ticks=levels,drawedges=True)
    cb.ax.tick_params(labelsize=7,length=2.5,width=.6)
    cb.ax.set_xticklabels([f"{v:.3g}" for v in levels])
    cb.set_label(label,fontsize=10)
    cb.outline.set_linewidth(.7)

def ncar_window(plane,index,shape,window,yz_center):
    if plane=="xz":
        if window=="legacy":
            bounds=((100,min(1120,shape[0])),(index,index+1),(256,min(506,shape[2])))
        else:
            bounds=((0,shape[0]),(index,index+1),(0,shape[2]))
    else:
        if window=="legacy":
            cy,cz=yz_center
            def interval(center,n):
                low=max(0,min(center-100,n-200))
                return low,min(n,low+200)
            bounds=((index,index+1),interval(cy,shape[1]),interval(cz,shape[2]))
        else:
            bounds=((index,index+1),(0,shape[1]),(0,shape[2]))
    if any(not 0<=a<b<=n for (a,b),n in zip(bounds,shape)):
        raise ValueError("Invalid plane/window; use --window full for small grids")
    return bounds

def ncar_plane_data(folder,nst,c,plane,index,window,yz_center):
    bounds=ncar_window(plane,index,c["stored_shape"],window,yz_center)
    h,v=("xyz".index(i) for i in plane)
    shape=(bounds[v][1]-bounds[v][0],bounds[h][1]-bounds[h][0])
    data,warnings=extract_profile(folder,nst,c,bounds)
    return {k:a.reshape(shape) for k,a in data.items()}, np.arange(*bounds[h]),np.arange(*bounds[v]),warnings

def ncar_arrows(data,xx,zz,plane,window,step=0):
    # Fortran VELVCT arrow-grid density, in-plane components and nonlinear
    # amplitude. Actual sample positions are used rather than redistributing
    # samples across an inconsistent viewport. No component overwriting.
    if step:
        ix=np.arange(0,len(xx),step); iz=np.arange(0,len(zz),step)
    elif plane=="xz":
        ix=np.unique(np.rint(np.linspace(0,len(xx)-1,41)).astype(int))
        iz=np.unique(np.rint(np.linspace(0,len(zz)-1,12)).astype(int))
    else:
        ix=np.unique(np.rint(np.linspace(0,len(xx)-1,40)).astype(int))
        iz=np.unique(np.rint(np.linspace(0,len(zz)-1,40)).astype(int))
    # For the transverse routine use the 2x2 forward averaging stated in the
    # original source, without changing either magnetic component.
    u,v=(data["B"+i] for i in plane)
    if plane=="yz" and min(u.shape)>1:
        def average(a):
            r=a.copy(); r[:-1,:-1]=.25*(a[:-1,:-1]+a[1:,:-1]+a[:-1,1:]+a[1:,1:])
            return r
        u,v=average(u),average(v)
    u=u[np.ix_(iz,ix)]; v=v[np.ix_(iz,ix)]
    mag=np.hypot(u,v)
    valid=np.isfinite(mag)&(mag>0)
    if not valid.any():
        return []
    maximum=float(np.max(mag[valid]))
    a0=.2*(np.sqrt(maximum) if plane=="xz" else maximum)
    u=np.divide(u,mag+a0,out=np.zeros_like(u),where=valid)
    v=np.divide(v,mag+a0,out=np.zeros_like(v),where=valid)
    # Open arrowhead and black shaft; maximum length follows lattice spacing.
    dh=float(np.median(np.diff(xx[ix]))) if len(ix)>1 else 1.
    dv=float(np.median(np.diff(zz[iz]))) if len(iz)>1 else 1.
    scale=.86*min(dh,dv)/max(float(np.max(np.hypot(u,v))),1e-12)
    X,Z=np.meshgrid(xx[ix],zz[iz])
    origin=np.column_stack((X[valid],Z[valid]))
    disp=scale*np.column_stack((u[valid],v[valid]))
    tail=origin-.5*disp; tip=origin+.5*disp
    perp=np.column_stack((-disp[:,1],disp[:,0]))
    left=tip-.28*disp+.14*perp; right=tip-.28*disp-.14*perp
    return np.concatenate([np.stack((tail,tip),axis=1),
                           np.stack((tip,left),axis=1),
                           np.stack((tip,right),axis=1)],axis=0)

def ncar_save(fig,path,args):
    path.parent.mkdir(parents=True,exist_ok=True)
    for fmt in args.formats:
        fig.savefig(path.with_suffix("."+fmt),dpi=args.dpi,facecolor="white",
                    bbox_inches="tight",pad_inches=.09)
    plt.close(fig)

def ncar_render_plane(data,xx,zz,nst,plane,index,c,args,out,limits):
    segments=[] if args.no_vectors else ncar_arrows(data,xx,zz,plane,args.window,args.arrow_step)
    if args.heat_stride is not None:
        step=args.heat_stride
    else:
        step=2 if plane=="xz" and args.window=="legacy" else 1
    # Original 510 x 125 XZ and 200 x 200 YZ heatmap samples; --heat-stride 1
    # plots native cells. Vectors use the un-sub-sampled data.
    ix=np.arange(0,len(xx),step); iz=np.arange(0,len(zz),step)
    if len(ix)<2 or len(iz)<2:
        raise ValueError("Too few heatmap points; reduce heat stride")
    for key in args.fields:
        field=data[key]
        if limits.get(key) is None:
            print(f"  WARNING: no finite {key} nst={nst:03d} {plane}; skipped",flush=True)
            continue
        label,group,signed=V5_FIELDS[key]
        cmap=ncar_palette(plane,signed); levels,norm=ncar_levels(limits[key],cmap)
        fig,ax=plt.subplots(figsize=(12,4.5) if plane=="xz" else (7.8,8.0))
        ax.contourf(xx[ix],zz[iz],np.ma.masked_invalid(field[np.ix_(iz,ix)]),
                    levels=levels,cmap=cmap,norm=norm,extend="neither",antialiased=False)
        if len(segments):
            ax.add_collection(LineCollection(segments,colors="black",linewidths=.58,
                                            zorder=3,capstyle="round"))
        ax.set_aspect("equal",adjustable="box")
        ax.set_xlim(xx[ix[0]],xx[ix[-1]]); ax.set_ylim(zz[iz[0]],zz[iz[-1]])
        normal="y" if plane=="xz" else "x"
        title=f"{label}   |   nst = {nst:03d}   |   {normal}/Δ = {index}"
        if not args.no_vectors:
            title+=f"   |   ({'B'+plane[0]}, {'B'+plane[1]})"
        ax.set_title(title,fontsize=12,pad=8)
        ax.set_xlabel(f"{plane[0]}/Δ"); ax.set_ylabel(f"{plane[1]}/Δ")
        ax.tick_params(direction="out",length=4,width=.8)
        ncar_colorbar(fig,ax,cmap,norm,levels,f"{label} ({unit(group,c)})")
        ncar_save(fig,out/"maps_2D"/f"nst_{nst:03d}"/f"{plane}_{index}"/f"{key}_{plane}_{index}_nst{nst:03d}",args)

def read_v5_box(root,nst):
    path=root/"head_3D"/f"head_box_nst_{nst:03d}.npz"
    with np.load(path,allow_pickle=False) as f:
        axes=tuple(np.array(f[k],dtype=float) for k in ("x_index","y_index","z_index"))
        peak=np.array(f["peak_xyz"],dtype=int).reshape(3)
        arrays={k:np.array(f[k],dtype=np.float32) for k in ("Bmag","Jx","ne")}
    expected=tuple(len(a) for a in axes[::-1])
    if any(a.shape!=expected for a in arrays.values()) or any(
        len(a)<2 or not np.all(np.diff(a)==1) for a in axes):
        raise ValueError(f"{path}: invalid native box coordinates or shape")
    if any(not a[0]<=p<=a[-1] for a,p in zip(axes,peak)):
        raise ValueError(f"{path}: peak outside box")
    peak_zyx=tuple(int(peak[i]-axes[i][0]) for i in (2,1,0))
    if not np.isfinite(arrays["Bmag"][peak_zyx]):
        raise ValueError(f"{path}: invalid magnetic peak")
    return axes,peak,arrays

def volume_camera(shape,elevation,azimuth):
    size=np.array(shape[::-1],dtype=float)-1
    center=size/2
    az,el=np.deg2rad([azimuth,elevation])
    view=np.array([np.cos(el)*np.cos(az),np.cos(el)*np.sin(az),np.sin(el)])
    right=np.array([-np.sin(az),np.cos(az),0.])
    up=np.cross(view,right)
    corners=np.array(list(itertools.product(*[(0.,s) for s in size])))
    projected=(corners-center)@np.stack((right,up,view)).T
    return center,right,up,view,corners,projected

def volume_image(a,limits,cmap,signed,args):
    # Orthographic direct volume rendering. Every native cell belongs to the
    # integration domain; no cut planes, no isosurface-only/point rendering.
    # Opacity is a documented scalar transfer function, not a data mask.
    center,right,up,view,corners,projected=volume_camera(a.shape,args.elevation,args.azimuth)
    low=projected.min(axis=0); high=projected.max(axis=0)
    width,height=high[:2]-low[:2]
    nx=max(2,int(args.volume_resolution*width/max(width,height)))
    ny=max(2,int(args.volume_resolution*height/max(width,height)))
    sx=np.linspace(low[0],high[0],nx,dtype=np.float32)
    sy=np.linspace(low[1],high[1],ny,dtype=np.float32)
    U,V=np.meshgrid(sx,sy)
    base=np.stack([center[i]+U*right[i]+V*up[i] for i in range(3)]).astype(np.float32)
    rgb=np.zeros((ny,nx,3),dtype=np.float32); remain=np.ones((ny,nx),np.float32)
    nsteps=max(1,int(np.ceil((high[2]-low[2])/args.volume_step)))
    dt=(high[2]-low[2])/nsteps
    lo,hi=limits; colors=np.asarray(cmap.colors,dtype=np.float32)
    # Front-to-back alpha compositing.
    for t in high[2]-(np.arange(nsteps)+.5)*dt:
        coords=(base+np.asarray(view*t,dtype=np.float32)[:,None,None])[::-1]
        values=map_coordinates(a,coords,order=1,mode="constant",cval=np.nan,prefilter=False)
        valid=np.isfinite(values)
        q=np.zeros_like(values)
        q[valid]=np.clip((values[valid]-lo)/(hi-lo),0,1)
        strength=np.abs(2*q-1) if signed else q
        strength=np.maximum((strength-args.opacity_floor)/(1-args.opacity_floor),0)
        alpha=(1-np.exp(-args.opacity*strength**args.opacity_power*dt))*valid
        weight=remain*alpha
        idx=np.minimum((q*len(colors)).astype(np.int32),len(colors)-1)
        rgb+=weight[...,None]*colors[idx]
        remain*=1-alpha
        if remain.max()<.001:
            break
    rgb+=remain[...,None]  # white background
    return np.clip(rgb,0,1), (low[0],high[0],low[1],high[1]), corners,projected

def volume_edges(ax,corners,proj,axes):
    # Outline the complete box, not any cross section. Back edges dashed.
    depth=proj[:,2]; depth_mid=(depth.min()+depth.max())/2
    for i,j in itertools.combinations(range(8),2):
        if np.count_nonzero(corners[i]!=corners[j])!=1:
            continue
        front=(depth[i]+depth[j])/2>=depth_mid
        ax.plot(proj[[i,j],0],proj[[i,j],1],color="#242424",lw=.8 if front else .55,
                alpha=.85 if front else .35,ls="-" if front else "--")
    # Label actual axis directions using 3 edges of the lowest corner.
    for k,name in enumerate("xyz"):
        candidates=[(i,j) for i,j in itertools.combinations(range(8),2)
                    if np.array_equal(np.flatnonzero(corners[i]!=corners[j]),[k])]
        if k==2:
            i,j=min(candidates,key=lambda ij: np.mean(proj[list(ij),0]))
            offset=(-8,0); ha="right"; va="center"
        else:
            i,j=min(candidates,key=lambda ij: np.mean(proj[list(ij),1]))
            offset=(0,-10); ha="center"; va="top"
        p=np.mean(proj[[i,j],:2],axis=0)
        ax.annotate(f"{name}/Δ: {int(axes[k][0])}–{int(axes[k][-1])}",
                    p,xytext=offset,textcoords="offset points",
                    fontsize=9,ha=ha,va=va,annotation_clip=False,
                    bbox={"facecolor":"white","edgecolor":"none","alpha":.8,"pad":1})

def ncar_render_volume(a,key,nst,axes,peak,c,args,out,limits):
    label,group,signed=V5_FIELDS[key]
    cmap=ncar_palette("xz",signed); levels,norm=ncar_levels(limits,cmap)
    image,extent,corners,projected=volume_image(a,limits,cmap,signed,args)
    fig,ax=plt.subplots(figsize=(8.6,8.0))
    ax.imshow(image,origin="lower",extent=extent,interpolation="nearest")
    volume_edges(ax,corners,projected,axes)
    ax.set_aspect("equal"); ax.margins(.10); ax.set_axis_off()
    ax.set_title(f"{V5_LABELS.get(key,label)}   |   nst = {nst:03d}\n"
                 f"Jet-head cube • ROI magnetic peak {tuple(int(i) for i in peak)}",
                 fontsize=12,pad=10)
    ncar_colorbar(fig,ax,cmap,norm,levels,f"{label} ({unit(group,c)})")
    ncar_save(fig,out/"head_3D_cubes"/f"nst_{nst:03d}"/f"{key}_cube_nst{nst:03d}",args)

def vtk_box(path,axes,arrays):
    # Legacy VTK binary structured points, x fastest, big-endian float32.
    # This is optional for external VisIt/ParaView rendering.
    path.parent.mkdir(parents=True,exist_ok=True)
    with path.open("wb") as f:
        dims=" ".join(str(len(a)) for a in axes)
        origin=" ".join(str(int(a[0])) for a in axes)
        f.write((f"# vtk DataFile Version 3.0\npaSr native jet-head cube\nBINARY\n"
                 f"DATASET STRUCTURED_POINTS\nDIMENSIONS {dims}\nORIGIN {origin}\n"
                 f"SPACING 1 1 1\nPOINT_DATA {math.prod(len(a) for a in axes)}\n").encode())
        for key,vtk_name in (("Bmag","magnetic_magnitude"),("Jx","jx_current"),
                             ("ne","electron_density")):
            f.write(f"SCALARS {vtk_name} float 1\nLOOKUP_TABLE default\n".encode())
            f.write(arrays[key].astype(">f4").tobytes(order="C")); f.write(b"\n")

def ncar_main():
    p=argparse.ArgumentParser(description="V5: separate NCAR-palette maps, complete magnetic-peak-centered 3D volume cubes; reuses V4 native boxes and profiles.")
    p.add_argument("--folder",type=Path,default=Path("/scratch/09804/ramchandra58088/3DdatapaSr"))
    p.add_argument("--v4-results",type=Path,default=Path("/scratch/09804/ramchandra58088/paSr_V4_results_1255649"))
    p.add_argument("--out",type=Path,default=Path("paSr_V5_NCAR_results"))
    p.add_argument("--nst",nargs="+",type=int,default=list(range(1,11)))
    p.add_argument("--plane",action="append",help="Repeat: xz:380, yz:peak (default both); yz:800 is a fixed transverse plane.")
    p.add_argument("--window",choices=["legacy","full"],default="legacy")
    p.add_argument("--yz-center",nargs=2,type=int,default=[380,380])
    p.add_argument("--yz-peak-center",action="store_true",help="Center transverse crop on the magnetic peak per snapshot.")
    p.add_argument("--config",type=Path,help="Optional V4-compatible configuration; default V4 provenance.")
    p.add_argument("--fields",nargs="+",choices=list(V5_FIELDS),default=[k for k,*_ in PANELS])
    p.add_argument("--formats",nargs="+",choices=["png","pdf"],default=["png"])
    p.add_argument("--dpi",type=int,default=600)
    p.add_argument("--heat-stride",type=int,help="Default XZ legacy=2, YZ=1. Use 1 for every native sample.")
    p.add_argument("--no-vectors",action="store_true")
    p.add_argument("--arrow-step",type=int,default=0,help="0 uses original lattice dimensions; positive is native cell spacing.")
    p.add_argument("--scale",choices=["snapshot","global"],default="snapshot",help="Snapshot matches Fortran; global uses same field limits across requested times per plane.")
    mode=p.add_mutually_exclusive_group()
    mode.add_argument("--only-2d",action="store_true"); mode.add_argument("--only-3d",action="store_true")
    p.add_argument("--volume-resolution",type=int,default=1100,help="Longest projected cube dimension in ray pixels.")
    p.add_argument("--volume-step",type=float,default=1.,help="Ray sampling interval in grid cells.")
    p.add_argument("--opacity",type=float,default=.13)
    p.add_argument("--opacity-floor",type=float,default=.06)
    p.add_argument("--opacity-power",type=float,default=1.6)
    p.add_argument("--elevation",type=float,default=25.)
    p.add_argument("--azimuth",type=float,default=-60.)
    p.add_argument("--export-vtk",action="store_true")
    p.add_argument("--copy-profiles",action="store_true",help="Copy existing V4 1D results, without recomputing or altering them.")
    args=p.parse_args()
    nsts=sorted(set(args.nst))
    if any(n not in range(1,11) for n in nsts):
        p.error("nst must be 1..10")
    if min(args.dpi,args.volume_resolution)<1 or args.arrow_step<0 or (args.heat_stride is not None and args.heat_stride<1):
        p.error("invalid plot resolution or stride")
    if args.volume_step<=0 or args.opacity<=0 or not 0<=args.opacity_floor<1 or args.opacity_power<=0:
        p.error("invalid volume transfer parameters")
    if not -90<args.elevation<90:
        p.error("elevation must lie between -90 and 90 degrees")
    source=args.config or args.v4_results/"provenance.json"
    if not source.is_file():
        p.error(f"Missing configuration: {source} (use --config or --v4-results)")
    supplied=json.loads(source.read_text()); c={**DEFAULT,**supplied.get("config",supplied)}
    config_check(c)
    if args.config and not args.only_2d:
        old=args.v4_results/"provenance.json"
        if not old.is_file():
            p.error("V4 provenance needed to verify matching cube calibration")
        d=json.loads(old.read_text()); oldc={**DEFAULT,**d.get("config",d)}
        if oldc!=c:
            p.error("Custom configuration differs from existing V4 box configuration; regenerate V4 boxes before using it")
    plane_specs=[]
    for value in args.plane or ["xz:380","yz:peak"]:
        try:
            plane,index=value.lower().split(":")
            if plane not in ("xz","yz") or (index=="peak" and plane!="yz"):
                raise ValueError()
            if index!="peak":
                index=int(index)
                if not 0<=index<c["stored_shape"][1 if plane=="xz" else 0]:
                    raise ValueError()
        except ValueError:
            p.error(f"Invalid plane {value}")
        if (plane,index) not in plane_specs:
            plane_specs.append((plane,index))
    if not args.only_3d and not args.folder.is_dir():
        p.error(f"Input folder missing: {args.folder}")
    require_boxes=not args.only_2d or any(i=="peak" for _,i in plane_specs) or args.yz_peak_center
    boxes={}
    if require_boxes:
        for n in nsts:
            try:
                boxes[n]=read_v5_box(args.v4_results,n)
            except (OSError,ValueError,KeyError) as exc:
                p.error(f"Missing or invalid V4 cube nst={n:03d}: {exc}")
    if args.copy_profiles and not (args.v4_results/"profiles_1D").is_dir():
        p.error("V4 profiles_1D directory absent")
    args.out.mkdir(parents=True,exist_ok=False)
    prov={"source_v4":str(args.v4_results.resolve()),"input":str(args.folder.resolve()),
          "config":c,"nst":nsts,"planes":{},"volume":{},
          "style_sources":["dByBxz18fMXr.f","dBtByz18MF.f","vJxBl18LLaN.f"],
          "renderer":"Matplotlib 14-band NCAR RGB tables; full-volume ray casting (no slices)",
          "indexing":"zero-based stored grid; Fortran index 381 corresponds to stored 380",
          "settings":{k:str(v) if isinstance(v,Path) else v for k,v in vars(args).items()},
          "calibration":"V4 moment scaling and charge convention are provisional; current not validated against original writer."}
    def record():
        (args.out/"provenance_v5.json").write_text(json.dumps(prov,indent=2))
    record()
    if not args.only_3d:
        for plane,requested in plane_specs:
            tag=f"{plane}:{requested}"; prov["planes"][tag]={}
            # For global color limits only, use a small temporary cache; snapshot
            # mode streams one native plane at a time to minimize quota usage.
            with tempfile.TemporaryDirectory(prefix=".v5_cache_",dir=args.out) as td:
                ranges={}; cached=[]
                for n in nsts:
                    index=int(boxes[n][1][0]) if requested=="peak" else requested
                    center=tuple(boxes[n][1][1:]) if args.yz_peak_center and plane=="yz" else tuple(args.yz_center)
                    print(f"Reading {plane}:{index}, nst={n:03d}",flush=True)
                    data,xx,zz,warnings=ncar_plane_data(args.folder,n,c,plane,index,args.window,center)
                    if plane=="yz" and n in boxes and not (
                        xx[0]<=boxes[n][1][1]<=xx[-1] and zz[0]<=boxes[n][1][2]<=zz[-1]):
                        warnings.append("Magnetic peak outside legacy transverse crop; use --yz-peak-center or --window full")
                    for w in warnings:
                        print("  WARNING: "+w,flush=True)
                    local={k:ncar_range(data[k],V5_FIELDS[k][2]) for k in args.fields}
                    prov["planes"][tag][str(n)]={"index":index,"horizontal":[int(xx[0]),int(xx[-1])],
                                                 "vertical":[int(zz[0]),int(zz[-1])],
                                                 "local_limits":local,"warnings":warnings}
                    if args.scale=="snapshot":
                        ncar_render_plane(data,xx,zz,n,plane,index,c,args,args.out,local)
                    else:
                        path=Path(td)/f"{n:03d}.npz"; np.savez(path,xx=xx,zz=zz,**data)
                        cached.append((n,index,path))
                        for k,r in local.items():
                            if r is None: continue
                            prev=ranges.get(k,r); ranges[k]=(min(prev[0],r[0]),max(prev[1],r[1]))
                    record()
                if args.scale=="global":
                    for n,index,path in cached:
                        with np.load(path) as f:
                            ncar_render_plane(f,f["xx"],f["zz"],n,plane,index,c,args,args.out,ranges)
                    prov["planes"][tag]["global_limits"]=ranges
                    record()
    if not args.only_2d:
        ranges={}
        for n,(axes,peak,arrays) in boxes.items():
            for k,a in arrays.items():
                r=ncar_range(a,k=="Jx")
                if r is None: continue
                prev=ranges.get(k,r); ranges[k]=(min(prev[0],r[0]),max(prev[1],r[1]))
        for n,(axes,peak,arrays) in boxes.items():
            print(f"Rendering full-volume cubes: nst={n:03d}, peak={tuple(peak)}",flush=True)
            local={k:ncar_range(a,k=="Jx") for k,a in arrays.items()}
            limits=ranges if args.scale=="global" else local
            prov["volume"][str(n)]={"peak_xyz":peak.tolist(),
                                   "bounds_inclusive":[[int(a[0]),int(a[-1])] for a in axes],
                                   "limits":limits}
            for k,a in arrays.items():
                if limits.get(k) is None:
                    print(f"  WARNING: missing finite volume {k}",flush=True); continue
                ncar_render_volume(a,k,n,axes,peak,c,args,args.out,limits[k])
            if args.export_vtk:
                vtk_box(args.out/"head_3D_cubes"/f"nst_{n:03d}"/f"head_nst{n:03d}.vtk",axes,arrays)
            record()
    if args.copy_profiles:
        shutil.copytree(args.v4_results/"profiles_1D",args.out/"profiles_1D")
        prov["profiles_1D"]="Copied existing V4 profiles unchanged (all V4 snapshots)"
    record()
    print(f"Finished: {args.out.resolve()}",flush=True)

# ------------------------ V6: native 3D vector and 1D figures ------------------
# V5 2D plotting is preserved unchanged (--v5). V6 uses V4 native cube/CSV data.
import re
from matplotlib.collections import PolyCollection
from matplotlib.colors import Normalize, TwoSlopeNorm
from matplotlib.ticker import MaxNLocator
from matplotlib import colormaps

V6_PROFILE_META = dict(V5_FIELDS)
V6_PROFILE_META.update({"nea":(r"$n_{ea}$","density",False),
                        "nej":(r"$n_{ej}$","density",False),
                        "npa":(r"$n_{pa}$","density",False),
                        "npj":(r"$n_{pj}$","density",False)})
V6_VOLUME_KEYS=("Bmag","Jx","ne","Ex","Ey","Ez","Emag")
V8_SIGNED_VOLUME={"Jx","Ex","Ey","Ez"}
V6_COLORS={"Bx":"#b83239","By":"#2166ac","Bz":"#138364",
           "Ex":"#b83239","Ey":"#2166ac","Ez":"#138364",
           "Jx":"#b83239","Jy":"#2166ac","Jz":"#138364"}

def v6_load_cube(root,nst):
    axes,peak,scalars=read_v5_box(root,nst)
    path=root/"head_3D"/f"head_box_nst_{nst:03d}.npz"
    with np.load(path,allow_pickle=False) as data:
        vectors=np.stack([np.asarray(data["B"+k],dtype=np.float32) for k in "xyz"],axis=-1)
        head_x=int(np.asarray(data["head_x"]).item())
    if vectors.shape!=scalars["Bmag"].shape+(3,):
        raise ValueError(f"{path}: inconsistent vector field dimensions")
    reconstructed=norm3(vectors[...,0],vectors[...,1],vectors[...,2])
    if not np.array_equal(np.isfinite(reconstructed),np.isfinite(scalars["Bmag"])):
        raise ValueError(f"{path}: Bmag and B vector validity differ")
    good=np.isfinite(reconstructed)
    if not good.any() or not np.allclose(reconstructed[good],scalars["Bmag"][good],rtol=3e-6,atol=2e-7):
        raise ValueError(f"{path}: stored |B| does not agree with sqrt(Bx^2+By^2+Bz^2)")
    return axes,peak,head_x,scalars,vectors

def v6_range(key,a):
    return ncar_range(a,key in V8_SIGNED_VOLUME)

def v6_style(key,r):
    # Retain the original Fortran/NCAR RGB tables in 3D as well as 2D.
    # The signed 3D palette uses the XZ table; magnitudes use NCAR_POS.
    # The volume compositor still blends colors along the viewing ray.
    cmap=ncar_palette("xz",key in V8_SIGNED_VOLUME)
    _,norm=ncar_levels(r,cmap)
    return cmap,norm

def v6_transfer(q,signed,args,scale):
    # Signed scalars: opacity depends on |Jx|, NOT sign. Positive scalars:
    # opacity depends on relative strength. This is display only.
    t=np.abs(2*q-1) if signed else q
    t=np.clip((t-args.opacity_floor)/(1-args.opacity_floor),0,1)
    return scale*t**args.opacity_power

def v6_volume_image(a,key,r,args,camera):
    center,right,up,view,corners,projected=camera
    low=projected.min(axis=0); high=projected.max(axis=0)
    width,height=high[:2]-low[:2]
    nx=max(2,int(args.volume_resolution*width/max(width,height)))
    ny=max(2,int(args.volume_resolution*height/max(width,height)))
    sx=np.linspace(low[0],high[0],nx,dtype=np.float32)
    sy=np.linspace(low[1],high[1],ny,dtype=np.float32)
    U,V=np.meshgrid(sx,sy); base=np.stack([center[i]+U*right[i]+V*up[i] for i in range(3)]).astype(np.float32)
    # Compute each ray's entry and exit with the cube. Avoid sampling outside it.
    near=np.full(U.shape,np.inf,np.float32); far=np.full(U.shape,-np.inf,np.float32)
    extent=(np.array(a.shape[::-1])-1).astype(np.float32)
    hit=np.ones(U.shape,bool)
    for i in range(3):
        if abs(view[i])<1e-10:
            hit&=(base[i]>=0)&(base[i]<=extent[i]); continue
        t0=(0-base[i])/view[i]; t1=(extent[i]-base[i])/view[i]
        near=np.minimum(near,np.maximum(t0,t1))
        far=np.maximum(far,np.minimum(t0,t1))
    hit&=near>far
    yidx,xidx=np.nonzero(hit)
    base=base[:,yidx,xidx]
    near=near[yidx,xidx]; far=far[yidx,xidx]
    remain=np.ones(len(near),np.float32)
    accumulated=np.zeros((len(near),3),np.float32)
    cmap,_=v6_style(key,r)
    colors=np.asarray(cmap.colors,dtype=np.float32)
    lo,hi=r
    scale=args.opacity * (1.45 if key=="Jx" else 1.)
    # Every ray traverses the full cube; all native voxels are retained.
    length=near-far
    for k in range(int(np.ceil(float(length.max(initial=0))/args.volume_step))):
        start=k*args.volume_step
        dt=np.minimum(args.volume_step,np.maximum(length-start,0))
        active=np.flatnonzero((dt>0)&(remain>.002))
        if not len(active): break
        t=near[active]-start-.5*dt[active]
        coords=(base[:,active]+view.astype(np.float32)[:,None]*t)[::-1]
        # Clip only tiny floating point roundoff at mathematical boundaries.
        coords=np.clip(coords,0,extent[::-1,None])
        sample=map_coordinates(a,coords,order=1,mode="nearest",prefilter=False)
        valid=np.isfinite(sample)
        q=np.zeros_like(sample)
        q[valid]=np.clip((sample[valid]-lo)/(hi-lo),0,1)
        alpha=(1-np.exp(-v6_transfer(q,key in V8_SIGNED_VOLUME,args,scale)*dt[active]))*valid
        weights=remain[active]*alpha
        color_index=np.clip(np.floor(q*len(colors)).astype(int),0,len(colors)-1)
        accumulated[active]+=weights[:,None]*colors[color_index]
        remain[active]*=(1-alpha)
    # White background, physically meaningful optical compositing.
    image=np.ones((ny,nx,3),np.float32)
    image[yidx,xidx]=accumulated+remain[:,None]
    return np.clip(image,0,1),(low[0],high[0],low[1],high[1])

def v6_camera(cube,args):
    return volume_camera(cube.shape,args.elevation,args.azimuth)

def v6_project(points,camera):
    center,right,up,view,*_=camera
    return (points-center)@np.stack((right,up,view)).T

def v6_colorbar(fig,ax,key,r,c,label=None):
    cmap,norm=v6_style(key,r)
    sm=ScalarMappable(norm=norm,cmap=cmap); sm.set_array([])
    levels=np.linspace(*r,15)
    cb=fig.colorbar(sm,ax=ax,orientation="horizontal",fraction=.065,pad=.075,aspect=35,
                    boundaries=levels,ticks=levels[::2],drawedges=True)
    cb.ax.tick_params(labelsize=9)
    if label is None: label=V6_PROFILE_META[key][0]+" ("+unit(V6_PROFILE_META[key][1],c)+")"
    cb.set_label(label,fontsize=12)
    cb.outline.set_linewidth(.65)

def v6_box_axes(ax,camera,axes):
    corners,proj=camera[-2:]
    # Complete cube, with unobtrusive back edges and accurate native bounds.
    volume_edges(ax,corners,proj,axes)
    minxy=proj[:,:2].min(axis=0);maxxy=proj[:,:2].max(axis=0)
    margin=.085*max(maxxy-minxy)
    ax.set_xlim(minxy[0]-margin,maxxy[0]+margin)
    ax.set_ylim(minxy[1]-margin,maxxy[1]+margin)
    ax.set_aspect("equal");ax.set_axis_off()

def v6_save(fig,path,args,dpi=None):
    path.parent.mkdir(parents=True,exist_ok=True)
    for fmt in args.formats:
        fig.savefig(path.with_suffix("."+fmt),dpi=dpi or args.dpi,facecolor="white",bbox_inches="tight",pad_inches=.12)
    plt.close(fig)

def v6_volume_plot(a,key,r,nst,axes,peak,c,args,out):
    camera=v6_camera(a,args)
    im,extent=v6_volume_image(a,key,r,args,camera)
    fig,ax=plt.subplots(figsize=v7_figsize(axes))
    ax.imshow(im,origin="lower",extent=extent,interpolation="bilinear")
    v6_box_axes(ax,camera,axes)
    label=V6_PROFILE_META[key][0]
    ax.set_title(f"{label}   |   nst = {nst:03d}\nNative volume  •  {v7_region_label(axes,peak)}",fontsize=14,pad=12)
    v6_colorbar(fig,ax,key,r,c)
    v6_save(fig,out/f"{key}_volume_nst{nst:03d}",args)

def v6_glyph_positions(vectors,stride):
    # Sample explicit native cells. x/y/z component values are not normalized,
    # and no artificial vector is assigned to scalar density.
    nz,ny,nx,_=vectors.shape
    def points(n):
        # Use the center of sampling bins; avoid clipping arrowheads at cube faces.
        return np.unique(np.clip(np.arange(stride//2,n,stride),0,n-1)).astype(int) if n>stride//2 else np.array([n//2])
    z,y,x=np.meshgrid(points(nz),points(ny),points(nx),indexing="ij")
    xyz=np.column_stack([x.ravel(),y.ravel(),z.ravel()]).astype(float)
    vec=vectors[z,y,x].reshape(-1,3)
    mag=np.linalg.norm(vec,axis=1)
    valid=np.isfinite(vec).all(axis=1)&(mag>0)
    return xyz[valid],vec[valid],mag[valid]

def v6_arrow_mesh(origin,vector,maxmag,stride,arrow_scale):
    # Physically oriented 3D arrow: a cylinder plus cone; length is proportional
    # to the TRUE |B| relative to the selected normalization.
    magnitude=float(np.linalg.norm(vector))
    u=vector/magnitude
    length=arrow_scale*stride*magnitude/max(maxmag,1e-30)
    if length<=0: return []
    ref=np.array([0.,0.,1.]) if abs(u[2])<.9 else np.array([0.,1.,0.])
    a=np.cross(u,ref);a/=np.linalg.norm(a);b=np.cross(u,a)
    phi=np.arange(8)*2*np.pi/8
    ring=np.cos(phi)[:,None]*a+np.sin(phi)[:,None]*b
    # Glyph centered at the actual sample coordinate.
    tail=origin-.5*length*u; tip=origin+.5*length*u; shoulder=tip-.32*length*u
    radius=.066*length
    bottom=tail+radius*ring;top=shoulder+radius*ring;cone=shoulder+2.0*radius*ring
    faces=[]
    for j in range(8):
        k=(j+1)%8
        faces.append(np.array([bottom[j],bottom[k],top[k],top[j]]))
        faces.append(np.array([cone[j],cone[k],tip]))
    faces.append(bottom[::-1]);faces.append(cone[::-1])
    return faces

def v6_glyph_plot(vectors,r,nst,axes,peak,c,args,out,family="B"):
    key=family+"mag";name="magnetic" if family=="B" else "electric"
    xyz,vec,mag=v6_glyph_positions(vectors,args.glyph_stride)
    camera=v6_camera(vectors[...,0],args)
    cmap,norm=v6_style(key,r)
    polys=[]; rgb=[]; depths=[]
    light=camera[3]+.45*camera[2]-.3*camera[1];light/=np.linalg.norm(light)
    for p,b,m in zip(xyz,vec,mag):
        color=np.asarray(cmap(norm(m))[:3])
        for f in v6_arrow_mesh(p,b,r[1],args.glyph_stride,args.glyph_scale):
            pr=v6_project(f,camera)
            normal=np.cross(f[1]-f[0],f[2]-f[0])
            nn=np.linalg.norm(normal)
            intensity=.58+.42*abs(np.dot(normal,light)/nn) if nn>0 else .8
            polys.append(pr[:,:2]);rgb.append(np.clip(color*intensity,0,1))
            depths.append(pr[:,2].mean())
    order=np.argsort(depths)  # far-to-near painter's order for solid arrow meshes
    fig,ax=plt.subplots(figsize=v7_figsize(axes))
    if len(order):
        ax.add_collection(PolyCollection([polys[i] for i in order],facecolors=[rgb[i] for i in order],edgecolors="none",antialiaseds=True))
    v6_box_axes(ax,camera,axes)
    ax.set_title(f"Three-dimensional {name} vector field   |   nst = {nst:03d}\n"
                 f"Native $({family}_x,{family}_y,{family}_z)$ arrows • stride {args.glyph_stride} cells",fontsize=14,pad=12)
    v6_colorbar(fig,ax,key,r,c,label=V6_PROFILE_META[key][0]+" (color and arrow length; "+unit(family,c)+")")
    v6_save(fig,out/f"{family}_vector_cube_nst{nst:03d}",args)
    return len(xyz)

def v6_interpolate(vectors,p):
    # p is a vector or array of vectors in LOCAL xyz coordinates.
    p=np.asarray(p,dtype=float).reshape(-1,3)
    return np.column_stack([map_coordinates(vectors[...,i],p[:,::-1].T,order=1,
                            mode="constant",cval=np.nan,prefilter=False) for i in range(3)])

def v6_streamlines(vectors,args,r):
    # Lines integrate dr/ds = ±B/|B| along arc length, RK4; both directions
    # from interior regular seeds. Not particle trajectories or time paths.
    nz,ny,nx,_=vectors.shape
    size=np.array([nx-1,ny-1,nz-1],float)
    count=args.line_seeds
    counts=np.minimum(40,np.maximum(1,np.rint(count*size/size.min()).astype(int)))
    if math.prod(counts)>20000:
        raise ValueError("Too many fieldline seeds; reduce --line-seeds")
    seeds=np.array(list(itertools.product(*[np.linspace(.12*s,.88*s,int(n)) for s,n in zip(size,counts)])))
    ds=args.line_step; bmin=max(r[1]*args.line_min_fraction,1e-12)
    maxsteps=int(np.ceil(args.line_length/ds))
    def deriv(p):
        b=v6_interpolate(vectors,p); m=np.linalg.norm(b,axis=1)
        ok=np.isfinite(b).all(axis=1)&(m>=bmin)
        return np.divide(b,m[:,None],out=np.full_like(b,np.nan),where=ok[:,None])
    def trace(sign):
        p=seeds.copy(); paths=[[v.copy()] for v in p]
        alive=np.ones(len(p),bool)
        for _ in range(maxsteps):
            ind=np.flatnonzero(alive)
            if not len(ind):break
            x=p[ind]
            k1=sign*deriv(x);k2=sign*deriv(x+.5*ds*k1)
            k3=sign*deriv(x+.5*ds*k2);k4=sign*deriv(x+ds*k3)
            q=x+(ds/6)*(k1+2*k2+2*k3+k4)
            ok=np.isfinite(q).all(axis=1)&(q>=0).all(axis=1)&(q<=size).all(axis=1)
            alive[ind[~ok]]=False
            p[ind[ok]]=q[ok]
            for j,z in zip(ind[ok],q[ok]): paths[j].append(z.copy())
        return paths
    forward,back=trace(1),trace(-1)
    lines=[np.array(b[:0:-1]+f) for b,f in zip(back,forward) if len(b)+len(f)>5]
    return lines

def v6_line_plot(vectors,r,nst,axes,peak,c,args,out):
    lines=v6_streamlines(vectors,args,r)
    camera=v6_camera(vectors[...,0],args)
    cmap,norm=v6_style("Bmag",r)
    segs=[];colors=[];depth=[]
    for a in lines:
        p=v6_project(a,camera)
        b=v6_interpolate(vectors,.5*(a[:-1]+a[1:]))
        mag=np.linalg.norm(b,axis=1);good=np.isfinite(mag)
        seg=np.stack([p[:-1,:2],p[1:,:2]],axis=1)
        segs.extend(seg[good]);colors.extend(cmap(norm(mag[good])))
        depth.extend(.5*(p[:-1,2]+p[1:,2])[good])
    idx=np.argsort(depth)
    fig,ax=plt.subplots(figsize=v7_figsize(axes))
    if len(idx):
        s=np.asarray(segs)[idx];cc=np.asarray(colors)[idx]
        ax.add_collection(LineCollection(s,colors="#293343",linewidths=2.,alpha=.42))
        ax.add_collection(LineCollection(s,colors=cc,linewidths=1.2,alpha=.96))
    v6_box_axes(ax,camera,axes)
    ax.set_title(f"Three-dimensional magnetic field lines   |   nst = {nst:03d}\n"
                 r"RK4 integration of $d\mathbf{r}/ds=\mathbf{B}/|\mathbf{B}|$ in the native cube",fontsize=14,pad=12)
    v6_colorbar(fig,ax,"Bmag",r,c)
    v6_save(fig,out/f"B_fieldlines_cube_nst{nst:03d}",args)
    return len(lines),lines

def v6_vtk(path,axes,scalars,vectors,extra=None):
    # Native VisIt/ParaView-readable legacy VTK, big-endian binary.
    # All values are lossless float32 native cube samples; x varies fastest.
    path.parent.mkdir(parents=True,exist_ok=True)
    dims=" ".join(str(len(a)) for a in axes)
    origin=" ".join(str(int(a[0])) for a in axes)
    n=math.prod(len(a) for a in axes)
    with path.open("wb") as f:
        f.write((f"# vtk DataFile Version 3.0\npaSr native jet-head field cube\nBINARY\n"
               f"DATASET STRUCTURED_POINTS\nDIMENSIONS {dims}\nORIGIN {origin}\n"
               f"SPACING 1 1 1\nPOINT_DATA {n}\n").encode())
        for name,key in (("Bmag","Bmag"),("Jx","Jx"),("electron_density","ne")):
            f.write(f"SCALARS {name} float 1\nLOOKUP_TABLE default\n".encode())
            f.write(scalars[key].astype(">f4").tobytes(order="C")+b"\n")
        for name,xyz in {"B_field":vectors,**(extra or {})}.items():
            f.write(f"VECTORS {name} float\n".encode())
            f.write(xyz.astype(">f4").tobytes(order="C")+b"\n")
            f.write(f"SCALARS {name}_magnitude float 1\nLOOKUP_TABLE default\n".encode()) if name!="B_field" else None
            if name!="B_field":
                f.write(norm3(xyz[...,0],xyz[...,1],xyz[...,2]).astype(">f4").tobytes(order="C")+b"\n")

def v6_vtk_lines(path,axes,lines,vectors):
    # Export integrated magnetic field lines with actual Cartesian coordinates.
    n=sum(len(a) for a in lines)
    if not n: return
    path.parent.mkdir(parents=True,exist_ok=True)
    p=np.concatenate(lines);b=v6_interpolate(vectors,p)
    xyz=p+np.array([a[0] for a in axes])
    with path.open("wb") as f:
        f.write((f"# vtk DataFile Version 3.0\npaSr magnetic field line geometry\nBINARY\n"
                 f"DATASET POLYDATA\nPOINTS {n} float\n").encode())
        f.write(xyz.astype(">f4").tobytes()+b"\n")
        f.write(f"LINES {len(lines)} {n+len(lines)}\n".encode())
        k=0
        for a in lines:
            f.write(np.r_[len(a),np.arange(k,k+len(a))].astype(">i4").tobytes());k+=len(a)
        f.write(f"\nPOINT_DATA {n}\nSCALARS Bmag float 1\nLOOKUP_TABLE default\n".encode())
        f.write(np.linalg.norm(b,axis=1).astype(">f4").tobytes()+b"\n")

def v6_read_csv(path):
    a=np.genfromtxt(path,delimiter=",",names=True,dtype=float,encoding="utf-8")
    if a.dtype.names is None or not a.size:
        raise ValueError(f"Empty/malformed CSV: {path}")
    return np.atleast_1d(a)

def v6_profile_limits(lines,fields):
    result={}
    for name,_,data in lines:
        for key in fields:
            f=data[key][np.isfinite(data[key])]
            if len(f):
                mx=float(np.abs(f).max())
                result[(name,key)]=max(result.get((name,key),0.),mx)
    return result

def v6_profile_plot(x,y,key,limit,title,xlabel,c,args,out,markers=(),time=False):
    label,group,signed=V6_PROFILE_META[key]
    fig,ax=plt.subplots(figsize=(9,3.8),layout="constrained")
    linecolor=V6_COLORS.get(key,"#263c66" if group!="density" else "#187f78")
    ax.plot(x,y,color=linecolor,lw=1.45,marker="o" if time else None,ms=4)
    if signed:
        ax.axhline(0,linewidth=.65,color="#777777",zorder=0)
    if np.isfinite(y).any():
        limit=max(limit,1e-12)
        ax.set_ylim(-1.055*limit if signed else 0.,1.055*limit)
    else:
        ax.text(.5,.5,"No valid data",transform=ax.transAxes,ha="center",va="center")
    for value,name,color in markers:
        if x.min()<=value<=x.max():
            ax.axvline(value,ls="--",lw=1.0,color=color,label=name)
    if markers and ax.get_legend_handles_labels()[0]:
        ax.legend(loc="best",fontsize=9,frameon=False)
    ax.set_title(title,fontsize=13)
    ax.set_ylabel(f"{label} ({unit(group,c)})",fontsize=11)
    ax.set_xlabel(xlabel,fontsize=11)
    ax.grid(True,alpha=.19)
    ax.tick_params(direction="out")
    if len(x)>1 and np.nanmax(x)>np.nanmin(x):
        ax.set_xlim(x.min(),x.max())
    v6_save(fig,out,args,dpi=args.profile_dpi)

def v6_profiles(root,nsts,heads,c,args,out):
    source=root/"profiles_1D"
    dest=out/"profiles_1D"
    lines=[]
    for n in nsts:
        for name in ("x_axis","x_Bpeak","y_Bpeak","z_Bpeak"):
            path=source/"spatial"/f"{name}_nst_{n:03d}.csv"
            if not path.is_file():
                raise FileNotFoundError(f"Missing V4 profile CSV {path}; generate V4 --profiles first")
            data=v6_read_csv(path)
            if any(k not in data.dtype.names for k in args.profile_fields):
                raise ValueError(f"Missing requested field(s) in {path}")
            lines.append((name,n,data))
            copy=dest/"csv"/"spatial"/path.name
            copy.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(path,copy)
    limits=v6_profile_limits(lines,args.profile_fields)
    count=0
    for name,n,data in lines:
        axis=name[0];x=data[axis+"_index"];peak,head_x=heads[n]
        fixed=", ".join(f"{a}={int(data[a+'_index'][0])}" for a in "xyz" if a!=axis)
        markers=[]
        if axis=="x":markers.append((head_x,"density head","#d18a00"))
        markers.append((peak["xyz".index(axis)],"ROI magnetic peak" if name.endswith("Bpeak") else "projected peak x","#8f4db1"))
        print(f"Separate 1D profiles: nst={n:03d}, {name}",flush=True)
        for key in args.profile_fields:
            limit=limits.get((name,key),0.)
            if args.profile_scale=="snapshot":
                y=data[key];finite=y[np.isfinite(y)];limit=float(np.abs(finite).max()) if len(finite) else 0.
            v6_profile_plot(x,data[key],key,limit,
                            f"{V6_PROFILE_META[key][0]}  |  nst = {n:03d}  |  {name} ({fixed})",
                            f"{axis}/Δ (stored index)",c,args,
                            dest/"spatial"/f"nst_{n:03d}"/name/f"{key}_{name}_nst{n:03d}",markers)
            count+=1
    paths=sorted((source/"time_series").glob("*.csv"))
    if not paths: raise FileNotFoundError("No V4 probe time-series CSVs")
    for path in paths:
        d=v6_read_csv(path)
        if not args.time_series_all:
            d=d[np.isin(d["nst"],nsts)]
        if not len(d):continue
        # Retain time-series CSV exactly; plots use requested snapshot subset.
        copy=dest/"csv"/"time_series"/path.name
        copy.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(path,copy)
        t=d["nominal_time"]
        label="Nominal saved time (normalization unverified)"
        if not np.isfinite(t).all() or (len(t)>1 and np.any(np.diff(t)<=0)):
            t=d["nst"];label="Snapshot nst"
        for key in args.profile_fields:
            y=d[key];f=y[np.isfinite(y)];limit=float(np.abs(f).max()) if len(f) else 0.
            title=path.stem+" (moving ROI peak)" if path.stem=="moving_Bpeak" else path.stem+" (fixed probe)"
            v6_profile_plot(t,y,key,limit,f"{V6_PROFILE_META[key][0]}  |  {title}",label,
                            c,args,dest/"time_series"/path.stem/f"{key}_{path.stem}",time=True)
            count+=1
    return count

# Optional native VTK renderer (VisIt-compatible visualization pipeline).
# No VTK import is needed by the default portable renderer. VTK must be built
# with a working display, EGL or OSMesa context for --renderer vtk.
def v6_vtk_render_window(args):
    import vtk,os
    if os.environ.get("DISPLAY"):
        window=vtk.vtkRenderWindow()
    elif hasattr(vtk,"vtkEGLRenderWindow"):
        window=vtk.vtkEGLRenderWindow()
    elif hasattr(vtk,"vtkOSOpenGLRenderWindow"):
        window=vtk.vtkOSOpenGLRenderWindow()
    else:
        raise RuntimeError("VTK has no headless EGL/OSMesa render window and DISPLAY is unset; use --renderer software or open exported VTK in VisIt.")
    window.SetOffScreenRendering(1)
    window.SetSize(args.vtk_image_size,args.vtk_image_size)
    window.SetMultiSamples(4)
    return window

def v6_vtk_lookup(key,r):
    import vtk
    cmap,norm=v6_style(key,r)
    table=vtk.vtkLookupTable();table.SetNumberOfTableValues(cmap.N);table.SetRange(*r)
    for j,row in enumerate(cmap(np.arange(cmap.N))):table.SetTableValue(j,*map(float,row))
    table.Build()
    return table

def v6_vtk_scene(axes,key,r,title,c,args,path,actors,volume=None):
    import vtk
    renderer=vtk.vtkRenderer();renderer.SetBackground(1.,1.,1.)
    # World-space grid coordinates, consistent camera and scalar bar.
    bounds=tuple(float(z) for a in axes for z in (a[0],a[-1]))
    center=np.array([(a[0]+a[-1])/2 for a in axes])
    size=max(a[-1]-a[0] for a in axes)
    _,right,up,view,_,_=volume_camera(tuple(len(a) for a in axes[::-1]),args.elevation,args.azimuth)
    camera=renderer.GetActiveCamera()
    camera.SetFocalPoint(*center);camera.SetPosition(*(center+3.5*size*view));camera.SetViewUp(*up)
    camera.ParallelProjectionOn();camera.SetParallelScale(.97*size)
    cube=vtk.vtkCubeAxesActor()
    cube.SetBounds(*bounds);cube.SetCamera(camera);cube.SetFlyModeToOuterEdges()
    cube.SetXTitle("x / Delta");cube.SetYTitle("y / Delta");cube.SetZTitle("z / Delta")
    for i in range(3):
        cube.GetTitleTextProperty(i).SetColor(.12,.12,.12)
        cube.GetLabelTextProperty(i).SetColor(.12,.12,.12)
    for a in actors:renderer.AddActor(a)
    if volume is not None:renderer.AddVolume(volume)
    renderer.AddActor(cube)
    scalarbar=vtk.vtkScalarBarActor();scalarbar.SetLookupTable(v6_vtk_lookup(key,r))
    scalarbar.SetOrientationToHorizontal();scalarbar.SetPosition(.15,.035)
    scalarbar.SetWidth(.70);scalarbar.SetHeight(.105);scalarbar.SetNumberOfLabels(6)
    scalarbar.SetLabelFormat("%.3g")
    scalarbar.SetTitle({"Bmag":"|B|","Jx":"Jx*","ne":"Electron density","Ex":"Ex","Ey":"Ey","Ez":"Ez","Emag":"|E|"}[key]+" ("+unit(V6_PROFILE_META[key][1],c)+")")
    scalarbar.GetTitleTextProperty().SetColor(.12,.12,.12);scalarbar.GetLabelTextProperty().SetColor(.12,.12,.12)
    renderer.AddActor2D(scalarbar)
    label=vtk.vtkTextActor();label.SetInput(title)
    label.GetPositionCoordinate().SetCoordinateSystemToNormalizedViewport();label.SetPosition(.5,.95)
    prop=label.GetTextProperty();prop.SetColor(.12,.12,.12);prop.SetJustificationToCentered();prop.SetVerticalJustificationToTop();prop.SetFontSize(max(24,args.vtk_image_size//62))
    renderer.AddActor2D(label)
    window=v6_vtk_render_window(args);window.AddRenderer(renderer);renderer.ResetCameraClippingRange()
    path.parent.mkdir(parents=True,exist_ok=True)
    try:
        window.Render()
        capture=vtk.vtkWindowToImageFilter();capture.SetInput(window);capture.ReadFrontBufferOff();capture.Update()
        writer=vtk.vtkPNGWriter();writer.SetFileName(str(path.with_suffix(".png")));writer.SetInputConnection(capture.GetOutputPort());writer.Write()
    finally:
        window.Finalize()

def v6_vtk_image(a,axes):
    import vtk
    from vtk.util.numpy_support import numpy_to_vtk
    img=vtk.vtkImageData();img.SetDimensions(*(len(t) for t in axes));img.SetOrigin(*(float(t[0]) for t in axes));img.SetSpacing(1.,1.,1.)
    scal=numpy_to_vtk(np.ascontiguousarray(a,dtype=np.float32).ravel(),deep=True);img.GetPointData().SetScalars(scal)
    return img

def v6_native_volume(a,key,r,nst,axes,peak,c,args,out):
    import vtk
    # Invalid samples are transparent in this renderer only. Native VTK exports
    # keep their actual values and missing-cell NaNs.
    safe=np.where(np.isfinite(a),a,0. if key in V8_SIGNED_VOLUME else r[0]).astype(np.float32)
    image=v6_vtk_image(safe,axes)
    colors=vtk.vtkColorTransferFunction();opacity=vtk.vtkPiecewiseFunction()
    cmap,_=v6_style(key,r)
    scale=args.opacity*(1.45 if key=="Jx" else 1.)
    # Piecewise-constant color bands with sharp transitions and continuous opacity.
    levels=np.linspace(*r,cmap.N+1)
    for j,rgb in enumerate(cmap.colors):
        colors.AddRGBPoint(float(levels[j]),*map(float,rgb))
        upper=float(levels[j+1]) if j==cmap.N-1 else float(np.nextafter(levels[j+1],levels[j]))
        colors.AddRGBPoint(upper,*map(float,rgb))
    for q in np.linspace(0.,1.,257):
        value=r[0]+q*(r[1]-r[0])
        alpha=1-np.exp(-v6_transfer(q,key in V8_SIGNED_VOLUME,args,scale))
        opacity.AddPoint(value,float(alpha))
    prop=vtk.vtkVolumeProperty();prop.SetColor(colors);prop.SetScalarOpacity(opacity);prop.SetInterpolationTypeToLinear()
    prop.SetScalarOpacityUnitDistance(1.);prop.ShadeOn();prop.SetAmbient(.64);prop.SetDiffuse(.36);prop.SetSpecular(.15);prop.SetSpecularPower(12.)
    mapper=vtk.vtkSmartVolumeMapper();mapper.SetInputData(image);mapper.SetRequestedRenderModeToRayCast();mapper.SetSampleDistance(args.volume_step)
    volume=vtk.vtkVolume();volume.SetMapper(mapper);volume.SetProperty(prop)
    v6_vtk_scene(axes,key,r,f"{key}  |  nst {nst:03d}  |  jet-head volume",c,args,out/f"{key}_volume_nst{nst:03d}",[],volume)

def v6_native_glyph(vectors,r,nst,axes,peak,c,args,out,family="B"):
    key=family+"mag"
    import vtk
    from vtk.util.numpy_support import numpy_to_vtk
    xyz,vec,mag=v6_glyph_positions(vectors,args.glyph_stride)
    xyz+=np.array([a[0] for a in axes])
    points=vtk.vtkPoints();points.SetData(numpy_to_vtk(np.ascontiguousarray(xyz),deep=True))
    p=vtk.vtkPolyData();p.SetPoints(points)
    v=numpy_to_vtk(np.ascontiguousarray(vec),deep=True);v.SetName(family+"_field");p.GetPointData().SetVectors(v)
    m=numpy_to_vtk(np.ascontiguousarray(mag),deep=True);m.SetName(key);p.GetPointData().SetScalars(m)
    arrow=vtk.vtkArrowSource();arrow.SetTipResolution(12);arrow.SetShaftResolution(12)
    arrow.SetTipLength(.32);arrow.SetTipRadius(.13);arrow.SetShaftRadius(.06)
    transform=vtk.vtkTransform();transform.Translate(-.5,0.,0.)
    centered=vtk.vtkTransformPolyDataFilter();centered.SetTransform(transform);centered.SetInputConnection(arrow.GetOutputPort())
    glyph=vtk.vtkGlyph3D();glyph.SetInputData(p);glyph.SetSourceConnection(centered.GetOutputPort())
    glyph.SetVectorModeToUseVector();glyph.OrientOn();glyph.SetScaleModeToScaleByVector();glyph.SetColorModeToColorByScalar()
    glyph.SetScaleFactor(args.glyph_scale*args.glyph_stride/max(r[1],1e-30));glyph.ClampingOff()
    mapper=vtk.vtkPolyDataMapper();mapper.SetInputConnection(glyph.GetOutputPort());mapper.SetLookupTable(v6_vtk_lookup(key,r));mapper.SetScalarRange(*r)
    actor=vtk.vtkActor();actor.SetMapper(mapper)
    actor.GetProperty().SetAmbient(.35);actor.GetProperty().SetDiffuse(.65)
    v6_vtk_scene(axes,key,r,f"Native {family}x, {family}y, {family}z vector field  |  nst {nst:03d}",c,args,out/f"{family}_vector_cube_nst{nst:03d}",[actor])
    return len(xyz)

def v6_native_lines(vectors,r,nst,axes,peak,c,args,out):
    import vtk
    from vtk.util.numpy_support import numpy_to_vtk
    lines=v6_streamlines(vectors,args,r)
    if not lines:
        # Portable renderer provides empty, annotated cube rather than failure.
        return v6_line_plot(vectors,r,nst,axes,peak,c,args,out)
    p=np.concatenate(lines);b=v6_interpolate(vectors,p);mag=np.linalg.norm(b,axis=1)
    xyz=p+np.array([a[0] for a in axes])
    points=vtk.vtkPoints();points.SetData(numpy_to_vtk(np.ascontiguousarray(xyz),deep=True))
    cell=vtk.vtkCellArray();k=0
    for a in lines:
        cell.InsertNextCell(len(a))
        for i in range(k,k+len(a)):cell.InsertCellPoint(i)
        k+=len(a)
    poly=vtk.vtkPolyData();poly.SetPoints(points);poly.SetLines(cell);poly.GetPointData().SetScalars(numpy_to_vtk(np.ascontiguousarray(mag),deep=True))
    tube=vtk.vtkTubeFilter();tube.SetInputData(poly);tube.SetRadius(.18);tube.SetNumberOfSides(9);tube.CappingOn()
    mapper=vtk.vtkPolyDataMapper();mapper.SetInputConnection(tube.GetOutputPort());mapper.SetLookupTable(v6_vtk_lookup("Bmag",r));mapper.SetScalarRange(*r)
    actor=vtk.vtkActor();actor.SetMapper(mapper)
    v6_vtk_scene(axes,"Bmag",r,f"Native magnetic field lines  |  nst {nst:03d}",c,args,out/f"B_fieldlines_cube_nst{nst:03d}",[actor])
    return len(lines),lines


# ------------------- V7: explicitly bounded native rectangular volume --------
def v7_region(args,c,n,old):
    """Extract the specified inclusive stored-index bounds directly from raw data.

    An unspecified axis retains its original V4 peak-centered bounds. Never
    extrapolate or resize the original cube. V4 head/peak coordinates are
    retained as reference diagnostics, not relabeled as this region's maximum.
    """
    old_axes,peak,head_x,old_scalars,old_vectors=old
    requested=(v8_xrange(args,n),args.y_range,args.z_range)
    bounds=[]
    for dim,(a,req,axis) in enumerate(zip(old_axes,requested,"xyz")):
        lo,hi=(int(a[0]),int(a[-1])) if req is None else map(int,req)
        if not 0<=lo<hi<c["stored_shape"][dim]:
            raise ValueError(f"{axis} bounds {lo}..{hi} invalid for stored shape {c['stored_shape']}; inclusive and at least two points required")
        bounds.append((lo,hi+1))
    bounds=tuple(bounds)
    original=tuple((int(a[0]),int(a[-1])+1) for a in old_axes)
    if bounds==original:
        return old,{"mode":"reused_native_V4","overlap_points":math.prod(len(a) for a in old_axes)}
    print(f"Reading native extended region nst={n:03d}: "+", ".join(f"{axis}={a}:{b-1}" for axis,(a,b) in zip("xyz",bounds)),flush=True)
    native,warnings=head_box_data(args.folder,n,c,bounds)
    for w in warnings: print("  WARNING: "+w,flush=True)
    axes=tuple(np.arange(a,b,dtype=np.float64) for a,b in bounds)
    scalars={k:native[k] for k in ("Bmag","Jx","ne")}
    vectors=np.stack([native["B"+a] for a in "xyz"],axis=-1)
    if any(v.shape!=tuple(len(a) for a in axes[::-1]) for v in scalars.values()):
        raise ValueError("Incorrect extended scalar dimensions")
    if vectors.shape!=scalars["Bmag"].shape+(3,):
        raise ValueError("Incorrect extended vector dimensions")
    # Validate the extended reader against every overlapping native V4 sample,
    # not just one peak point. This protects axis order and Yee averaging.
    common=tuple((max(a,x),min(b,y)) for (a,b),(x,y) in zip(bounds,original))
    overlap=0
    if all(a<b for a,b in common):
        ext_ix=tuple(slice(common[i][0]-bounds[i][0],common[i][1]-bounds[i][0]) for i in (2,1,0))
        old_ix=tuple(slice(common[i][0]-original[i][0],common[i][1]-original[i][0]) for i in (2,1,0))
        for name,a,b in [("B_vector",vectors,old_vectors)]+[(k,scalars[k],old_scalars[k]) for k in scalars]:
            if not np.allclose(a[ext_ix],b[old_ix],rtol=3e-6,atol=2e-7,equal_nan=True):
                raise ValueError(f"Extended {name} does not agree with native V4 on their overlap at nst={n:03d}; verify raw dataset and config")
        overlap=math.prod(b-a for a,b in common)
        print(f"  Verified {overlap:,} overlapping native points against V4",flush=True)
    else:
        print("  WARNING: no overlap with the original V4 ROI; same reader and configuration used, direct overlap validation unavailable",flush=True)
    if not all(a[0]<=p<=a[-1] for a,p in zip(axes,peak)):
        print("  WARNING: original jet-head ROI peak is outside the requested 3D region",flush=True)
    return (axes,peak,head_x,scalars,vectors),{"mode":"raw_native_extended",
          "overlap_points":overlap,"raw_warnings":warnings}

def v7_region_max(axes,scalars):
    a=scalars["Bmag"]
    if not np.isfinite(a).any(): raise ValueError("No finite magnetic samples in requested volume")
    k,j,i=np.unravel_index(np.nanargmax(a),a.shape)
    return {"Bmag_max":float(a[k,j,i]),"Bmag_max_xyz":[int(axes[0][i]),int(axes[1][j]),int(axes[2][k])]}

def v7_figsize(axes):
    # Keep data aspect ratio exactly equal; only change the page geometry.
    dimensions=np.array([len(a)-1 for a in axes])
    return (12.0,6.5) if dimensions[0]>1.8*max(dimensions[1:]) else (9,8.3)

def v7_region_label(axes,peak):
    inside=all(a[0]<=p<=a[-1] for a,p in zip(axes,peak))
    where="inside volume" if inside else "outside volume"
    return f"Original jet-head ROI peak {tuple(map(int,peak))} ({where})"


# ---------------- V9: fixed transverse jet center and NCAR 3D rendering ------
# Inclusive zero-based stored indices. The first six ranges were specified
# by the researcher. The last four continue head tracking and terminate at
# the V7 example. Each range contains the measured V4 density head/ROI peak.
V8_AXIAL_SCHEDULE={
    1:(100,200),2:(100,300),3:(200,400),4:(300,500),5:(400,620),
    6:(450,720),7:(500,820),8:(550,920),9:(600,1020),10:(700,1120)
}
V8_ELECTRIC_KEYS=("Ex","Ey","Ez","Emag")

def v8_xrange(args,n):
    if args.profiles_only or args.original_boxes:return None
    if args.x_range is not None:return tuple(args.x_range)
    override={row[0]:tuple(row[1:]) for row in (args.x_window or [])}
    return override.get(n,V8_AXIAL_SCHEDULE[n])

def v8_electric_data(args,c,n,axes,peak):
    """Read native Ex/Ey/Ez with the exact collocation used by V4."""
    bounds=tuple((int(a[0]),int(a[-1])+1) for a in axes)
    with Record(args.folder/f"efield_{n:03d}",c["marker_bytes"],c["endian"]) as rec:
        g=Grid(rec,c,(3,))
        e=np.stack([centered_box(g,i,bounds,(i,) if c["field_centering"]=="yee_backward" else ())*c["E_scale"]
                    for i in range(3)],axis=-1)
    expected=tuple(len(a) for a in axes[::-1])
    if e.shape!=expected+(3,):raise ValueError(f"Unexpected electric vector shape nst={n:03d}")
    scalar={f"E{k}":e[...,i] for i,k in enumerate("xyz")}
    scalar["Emag"]=norm3(e[...,0],e[...,1],e[...,2])
    if not np.isfinite(scalar["Emag"]).any():
        raise ValueError(f"No finite electric field samples for nst={n:03d}")
    # Validate the E reader on the native V4 x-direction B-peak profile if
    # the profile exists and its fixed transverse coordinates are included.
    path=args.v4_results/"profiles_1D"/"spatial"/f"x_Bpeak_nst_{n:03d}.csv"
    validated=0
    if path.is_file():
        old=v6_read_csv(path)
        if not all(k in old.dtype.names for k in ("x_index","y_index","z_index",*V8_ELECTRIC_KEYS)):
            raise ValueError(f"Unexpected electric profile columns in {path}")
        if not (np.isfinite(old["x_index"]).all() and np.all(old["x_index"]==old["x_index"].astype(int))
                and np.all(old["y_index"]==peak[1]) and np.all(old["z_index"]==peak[2])):
            raise ValueError(f"Unexpected coordinate layout in {path}")
        if axes[1][0]<=peak[1]<=axes[1][-1] and axes[2][0]<=peak[2]<=axes[2][-1]:
            use=(old["x_index"]>=axes[0][0])&(old["x_index"]<=axes[0][-1])
            ix=old["x_index"][use].astype(int)-int(axes[0][0])
            iy=int(peak[1]-axes[1][0]);iz=int(peak[2]-axes[2][0])
            if len(ix):
                for k in V8_ELECTRIC_KEYS:
                    if not np.allclose(scalar[k][iz,iy,ix],old[k][use],rtol=3e-6,atol=2e-7,equal_nan=True):
                        raise ValueError(f"Extended {k} differs from the overlapping native V4 profile nst={n:03d}; verify the raw dataset")
                validated=len(ix)
                print(f"  Verified electric field at {validated:,} native V4 profile points",flush=True)
    if not validated:
        print("  WARNING: no overlapping native V4 electric profile available; E extraction uses the same configured reader and centering",flush=True)
    return e,scalar,validated

def v8_field_max(axes,a,key):
    if not np.isfinite(a).any():raise ValueError(f"No finite samples for {key}")
    k,j,i=np.unravel_index(np.nanargmax(a),a.shape)
    return {key+"_max":float(a[k,j,i]),key+"_max_xyz":[int(axes[0][i]),int(axes[1][j]),int(axes[2][k])]}

def v8_vector_vtk(path,axes,scalar,vectors,name):
    """Write a separate native structured vector dataset, limiting file size.

    For electric output this stores Emag and E_field (Ex,Ey,Ez in Cartesian
    order), so no duplicated component arrays or point coordinates are saved.
    """
    path.parent.mkdir(parents=True,exist_ok=True)
    dims=" ".join(str(len(a)) for a in axes)
    origin=" ".join(str(int(a[0])) for a in axes)
    n=math.prod(len(a) for a in axes)
    if scalar.shape!=tuple(len(a) for a in axes[::-1]) or vectors.shape!=scalar.shape+(3,):
        raise ValueError("Vector VTK shape mismatch")
    with path.open("wb") as f:
        f.write((f"# vtk DataFile Version 3.0\npaSr native {name} vector volume\nBINARY\n"
                 f"DATASET STRUCTURED_POINTS\nDIMENSIONS {dims}\nORIGIN {origin}\n"
                 f"SPACING 1 1 1\nPOINT_DATA {n}\nSCALARS {name}mag float 1\nLOOKUP_TABLE default\n").encode())
        f.write(scalar.astype(">f4").tobytes(order="C"));f.write(b"\n")
        f.write(f"VECTORS {name}_field float\n".encode())
        f.write(vectors.astype(">f4").tobytes(order="C"));f.write(b"\n")


def v6_main():
    p=argparse.ArgumentParser(description="V9: expanding axial windows, fixed jet-centered transverse bounds 231..531, original NCAR color tables, high-resolution full 3D volumes/vectors, separate 1D curves and VisIt data. --v5 retains V5 maps.")
    p.add_argument("--v4-results",type=Path,default=Path("/scratch/09804/ramchandra58088/paSr_V4_results_1255649"))
    p.add_argument("--folder",type=Path,default=Path("/scratch/09804/ramchandra58088/3DdatapaSr"))
    p.add_argument("--out",type=Path,default=Path("paSr_V9_results"))
    p.add_argument("--nst",nargs="+",type=int,default=list(range(1,11)))
    p.add_argument("--x-range",nargs=2,type=int,metavar=("XMIN","XMAX"),help="Override schedule with one inclusive stored x interval for all selected snapshots.")
    p.add_argument("--x-window",nargs=3,type=int,action="append",metavar=("NST","XMIN","XMAX"),help="Override one scheduled snapshot; repeat as needed.")
    p.add_argument("--original-boxes",action="store_true",help="Retain V4 x bounds rather than the default expanding schedule.")
    p.add_argument("--y-range",nargs=2,type=int,metavar=("YMIN","YMAX"),help="Inclusive stored y indices; default 231..531 (381 +/- 150).")
    p.add_argument("--z-range",nargs=2,type=int,metavar=("ZMIN","ZMAX"),help="Inclusive stored z indices; default 231..531 (381 +/- 150).")
    p.add_argument("--formats",nargs="+",choices=["png","pdf"],default=["png"])
    p.add_argument("--dpi",type=int,default=900)
    p.add_argument("--profile-dpi",type=int,default=600)
    p.add_argument("--renderer",choices=["software","vtk"],default="software",help="VTK needs an EGL/OSMesa or working DISPLAY; software renderer has no VTK dependency.")
    p.add_argument("--vtk-image-size",type=int,default=6000)
    p.add_argument("--volume-resolution",type=int,default=2400,help="Longest image dimension in true volume ray samples (not mere PNG upscaling).")
    p.add_argument("--volume-step",type=float,default=.7,help="Ray sampling distance in native cells.")
    p.add_argument("--opacity",type=float,default=.48)
    p.add_argument("--opacity-floor",type=float,default=.075)
    p.add_argument("--opacity-power",type=float,default=1.15)
    p.add_argument("--elevation",type=float,default=24.)
    p.add_argument("--azimuth",type=float,default=-55.)
    p.add_argument("--scale",choices=["global","snapshot"],default="global")
    p.add_argument("--glyph-stride",type=int,default=12)
    p.add_argument("--glyph-scale",type=float,default=.84)
    p.add_argument("--line-seeds",type=int,default=5,help="Base interior seed count on shortest dimension; longer axes receive proportionally more (max 40 per axis).")
    p.add_argument("--line-step",type=float,default=.5)
    p.add_argument("--line-length",type=float,default=180.,help="Maximum arc length each integration direction (cells).")
    p.add_argument("--line-min-fraction",type=float,default=.015,help="Stop field line tracing below this fraction of color upper limit.")
    p.add_argument("--no-fieldlines",action="store_true")
    p.add_argument("--no-vtk-export",action="store_true")
    p.add_argument("--include-EJ-vectors",action="store_true",help="Additionally export full current vector to a separate VTK file; E vectors are included by default.")
    p.add_argument("--profile-fields",nargs="+",choices=list(V6_PROFILE_META),default=[k for k,*_ in PANELS])
    p.add_argument("--profile-scale",choices=["global","snapshot"],default="global")
    p.add_argument("--time-series-all",action="store_true",help="Plot all saved V4 probe times even when testing one spatial snapshot.")
    mode=p.add_mutually_exclusive_group()
    mode.add_argument("--only-3d",action="store_true");mode.add_argument("--profiles-only",action="store_true")
    args=p.parse_args()
    nsts=sorted(set(args.nst))
    if not nsts or any(not 1<=n<=10 for n in nsts):p.error("nst must be 1..10")
    windows=args.x_window or []
    if any(not 1<=row[0]<=10 for row in windows) or len({row[0] for row in windows})!=len(windows):
        p.error("--x-window requires a unique snapshot 1..10")
    if args.x_range is not None and windows:p.error("Choose --x-range or --x-window, not both")
    if args.original_boxes and (args.x_range is not None or windows):p.error("--original-boxes conflicts with explicit x windows")
    if min(args.dpi,args.profile_dpi,args.volume_resolution,args.glyph_stride,args.line_seeds)<1:
        p.error("Invalid resolution, stride or seed count")
    if min(args.volume_step,args.opacity,args.opacity_power,args.glyph_scale,args.line_step,args.line_length)<=0:
        p.error("Invalid render or integration settings")
    if not 0<=args.opacity_floor<1 or not 0<=args.line_min_fraction<1 or not -90<args.elevation<90:
        p.error("Invalid transfer, view or fieldline threshold")
    if args.renderer=="vtk" and not args.profiles_only:
        if args.formats!=["png"] or args.vtk_image_size<100:
            p.error("Native VTK rendering supports PNG and --vtk-image-size >=100")
        try:
            import vtk,os
            if not os.environ.get("DISPLAY") and not (hasattr(vtk,"vtkEGLRenderWindow") or hasattr(vtk,"vtkOSOpenGLRenderWindow")):
                p.error("VTK lacks headless rendering support; use --renderer software or use exported VTK files in VisIt")
        except ImportError:
            p.error("VTK not installed; use --renderer software or open exported VTK files in VisIt")
    c0=json.loads((args.v4_results/"provenance.json").read_text())
    c={**DEFAULT,**c0.get("config",c0)};config_check(c)
    if args.profiles_only and any(a is not None for a in (args.x_range,args.x_window,args.y_range,args.z_range)):
        p.error("Explicit 3D region bounds cannot be used with --profiles-only")
    if not args.profiles_only and not args.original_boxes:
        if args.y_range is None: args.y_range=(231,531)
        if args.z_range is None: args.z_range=(231,531)
    if args.out.exists(): p.error(f"Output directory already exists: {args.out}")
    boxes={};extraction={};electric={}
    for n in nsts:
        old=v6_load_cube(args.v4_results,n)
        boxes[n],extraction[n]=v7_region(args,c,n,old)
        del old
        if not args.profiles_only:
            axes,peak,head_x,scalars,vectors=boxes[n]
            print(f"Reading native electric field: nst={n:03d}",flush=True)
            ev,ef,points=v8_electric_data(args,c,n,axes,peak)
            electric[n]=ev;scalars.update(ef)
            extraction[n]["electric_profile_overlap_points"]=points
            if not axes[0][0]<=head_x<=axes[0][-1]:
                print(f"  WARNING density-defined head x={head_x} is outside the chosen range",flush=True)
            elif head_x==axes[0][-1]:
                print("  NOTE: density-defined head touches the upper x boundary; no ahead-of-head cells in this requested region",flush=True)
    heads={n:(b[1],b[2]) for n,b in boxes.items()}
    args.out.mkdir(parents=True,exist_ok=False)
    provenance={"source":str(args.v4_results.resolve()),"config":c,"nst":nsts,
                "settings":{k:str(v) if isinstance(v,Path) else v for k,v in vars(args).items()},
                "normalization":"Native collocated B and E, V4 overlap validation; J is provisional.",
                "volume":"Direct integration of the complete native volume with Fortran/NCAR 14-band RGB tables; opacity and ray compositing blend colors for display, not physical thresholds. Backend: "+args.renderer,
                "vectors":"Native Cartesian B and E vectors. Glyph length and color scale linearly with the magnitude of their own field; sampled on regular native grid.",
                "fieldlines":"Trilinear interpolation, bidirectional RK4 spatial field-line tracing; not particle trajectories.",
                "profiles":"Individual native spatial V4 CSV columns; global or snapshot limits; time series are fixed probes or moving peak explicitly distinguished.",
                "snapshots":{}}
    provenance.update({"version":"V9", "default_transverse_bounds_inclusive":[[231,531],[231,531]], "jet_center_yz":[381,381], "3d_color_tables":{"signed":"NCAR_XZ","positive":"NCAR_POS"},"indexing":"Zero-based stored indices, requested bounds inclusive; native spacing 1",
                       "default_x_schedule":V8_AXIAL_SCHEDULE,"extraction":extraction})
    def write(): (args.out/"provenance_v9.json").write_text(json.dumps(provenance,indent=2))
    write()
    if not args.profiles_only:
        ranges={}
        for _,_,_,s,_ in boxes.values():
            for k,a in s.items():
                r=v6_range(k,a)
                if r is None:continue
                old=ranges.get(k,r);ranges[k]=(min(old[0],r[0]),max(old[1],r[1]))
        for n,(axes,peak,head_x,scalars,vectors) in boxes.items():
            region_max=v7_region_max(axes,scalars)
            electric_max=v8_field_max(axes,scalars["Emag"],"Emag")
            print(f"Native 3D volume and total B vector: nst={n:03d}, original ROI peak={tuple(map(int,peak))}, region maximum={region_max}",flush=True)
            local={k:v6_range(k,a) for k,a in scalars.items()}
            limits=ranges if args.scale=="global" else local
            target=args.out/"head_3D"/f"nst_{n:03d}"
            for key in V6_VOLUME_KEYS:
                if limits.get(key) is None:raise ValueError(f"{key}: no finite samples for nst {n}")
                print(f"  Rendering {key}",flush=True)
                (v6_native_volume if args.renderer=="vtk" else v6_volume_plot)(scalars[key],key,limits[key],n,axes,peak,c,args,target)
            glyph_func=v6_native_glyph if args.renderer=="vtk" else v6_glyph_plot
            glyphs=glyph_func(vectors,limits["Bmag"],n,axes,peak,c,args,target)
            e_glyphs=glyph_func(electric[n],limits["Emag"],n,axes,peak,c,args,target,family="E")
            lines=[];line_count=0
            if not args.no_fieldlines:
                line_count,lines=(v6_native_lines if args.renderer=="vtk" else v6_line_plot)(vectors,limits["Bmag"],n,axes,peak,c,args,target)
            if not args.no_vtk_export:
                v6_vtk(target/f"head_native_vectors_nst{n:03d}.vtk",axes,scalars,vectors)
                v8_vector_vtk(target/f"head_electric_vectors_nst{n:03d}.vtk",axes,scalars["Emag"],electric[n],"E")
                if lines:v6_vtk_lines(target/f"B_fieldlines_nst{n:03d}.vtk",axes,lines,vectors)
                if args.include_EJ_vectors:
                    bounds=tuple((int(a[0]),int(a[-1])+1) for a in axes)
                    data,warnings=extract_profile(args.folder,n,c,bounds)
                    for w in warnings:print("  WARNING: "+w,flush=True)
                    shape=scalars["Jx"].shape
                    j=np.stack([data["J"+a].reshape(shape) for a in "xyz"],axis=-1)
                    if not np.allclose(j[...,0],scalars["Jx"],rtol=1e-6,atol=1e-6,equal_nan=True):
                        raise ValueError("Native Jx and extracted region current disagree; check moment calibration")
                    v8_vector_vtk(target/f"head_current_vectors_nst{n:03d}.vtk",axes,norm3(j[...,0],j[...,1],j[...,2]),j,"J")
            provenance["snapshots"][str(n)]={"Bpeak_xyz":peak.tolist(),"head_x":head_x,
                "native_bounds_inclusive":[[int(a[0]),int(a[-1])] for a in axes],
                "limits":limits,"local_limits":local,"glyph_count":glyphs,"electric_glyph_count":e_glyphs,"fieldline_count":line_count,
                "original_ROI_peak_inside_region":bool(all(a[0]<=p<=a[-1] for a,p in zip(axes,peak))),
                "region_magnetic_maximum":region_max,"region_electric_maximum":electric_max,"native_shape_xyz":[len(a) for a in axes]}
            write()
    if not args.only_3d:
        provenance["individual_1D_figures"]=v6_profiles(args.v4_results,nsts,heads,c,args,args.out)
    write();print(f"Finished: {args.out.resolve()}",flush=True)

if __name__=="__main__":
    if "--v5" in sys.argv:
        sys.argv.remove("--v5");ncar_main()
    elif "--legacy-v4" in sys.argv:
        sys.argv.remove("--legacy-v4");main()
    else:
        v6_main()
