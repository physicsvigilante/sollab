"""Checked convenience calls over the native exporter (corrected copy of historical/consolidation/overlay.py).

Only change: plot() now requires an explicit description and unit, so derived channels are labelled
as derived in the result file. Physical selection stays with the caller; rendering knows only
positions, vectors and scale.
"""
import numpy as np
from native_shapes import NativeOverlay


class Overlay(NativeOverlay):
    def _check(self, ident, point, size, glyphs, valid):
        ids = {item.findtext("ident") for item in self.scene.getroot()}
        if not ident or ids.intersection(glyphs):
            raise ValueError(f"Missing or duplicate glyph ID: {ident!r}")
        if not np.isfinite(size) or size <= 0:
            raise ValueError("Glyph scale or diameter must be positive and finite")
        if np.shape(point) != (2, self.view.n) or not np.all(np.isfinite(point)):
            raise ValueError("Expected a finite world-XY point per sample")
        if np.shape(valid) not in ((), (self.view.n,)) or np.asarray(valid).dtype != bool:
            raise ValueError("Expected a boolean visibility mask on the source grid")

    def arrow(self, ident, point, vector, scale, color, *, z=.12, valid=True):
        self._check(ident, point, scale, (ident+".shaft", ident+".head"), valid)
        if np.shape(vector) != (2, self.view.n) or not np.all(np.isfinite(vector)):
            raise ValueError("Expected a finite world-XY vector per sample")
        super().arrow(ident, point, vector, scale, color, z=z, valid=valid)

    def dot(self, ident, point, diameter, color, *, z=.13, valid=True):
        self._check(ident, point, diameter, (ident,), valid)
        super().dot(ident, point, diameter, color, z=z, valid=valid)

    def plot(self, name, values, description, unit):
        if not name or name == "time" or name in self.data or self.view.has(name):
            raise ValueError(f"Missing or duplicate plot channel: {name!r}")
        if not isinstance(description, str) or not description.strip() or not isinstance(unit, str) or not unit.strip():
            raise ValueError(f"Plot channel {name!r} needs an explicit description and unit")
        if np.shape(values) != (self.view.n,) or not np.all(np.isfinite(values)):
            raise ValueError("Expected a finite scalar per source sample")
        self.data[name] = values
        self.descriptions[name] = f"Derived after simulation (not a native variable): {description.strip()} [{unit.strip()}]"

    def trail(self, ident, point, lags, diameter, color, *, case=None):
        if case is None and (self.view.has("caseNumber") or self.view.has("caseLocalTime")):
            raise ValueError("Supply explicit case labels for a comparative trail")
        labels = self.view.read("caseNumber") if case is not None else np.zeros(self.view.n)
        clock = self.view.read("caseLocalTime") if case is not None else self.view.time
        if case is not None:
            np.testing.assert_array_equal(case, labels)
        cuts = np.r_[0, np.flatnonzero(np.diff(labels))+1, self.view.n]
        blocks = [slice(a,b) for a,b in zip(cuts[:-1],cuts[1:])]
        if len(blocks) != len(np.unique(labels)) or any(np.any(np.diff(clock[b])<=0) for b in blocks):
            raise ValueError("Trail requires contiguous cases and unambiguous local times")
        for i, lag in enumerate(lags, 1):
            if not np.isfinite(lag) or lag <= 0:
                raise ValueError("Trail lag must be positive and finite")
            index = np.zeros(self.view.n,dtype=int)
            visible = np.zeros(self.view.n,dtype=bool)
            for block in blocks:
                grid = clock[block]
                previous = np.searchsorted(grid,grid-lag,side="right")-1
                visible[block] = previous >= 0
                index[block] = block.start + np.maximum(previous,0)
            self.dot(f"{ident}.{i}",point[:,index],diameter,color,valid=visible)

    def write(self, prefix, reader, **provenance):
        if any(prefix.with_name(prefix.name+suffix).exists() for suffix in ("_res.mat","_visual.xml","_provenance.json")):
            raise FileExistsError(f"Output pair already exists: {prefix}")
        return super().write(prefix,reader,**provenance)


def body_com(view, members):
    """COM for explicitly selected native bodies with constant positive mass."""
    if not members or len(set(members)) != len(members):
        raise ValueError("Select a nonempty set of distinct bodies")
    masses = [view.read(f"{body}.m") for body in members]
    if any(np.any(m<=0) or np.ptp(m)!=0 for m in masses):
        raise ValueError("COM helper requires positive constant masses")
    return sum(m*view.vec2(body,("r[1]","r[2]")) for body,m in zip(members,masses))/sum(masses)


def on_playback(playback, sources, select):
    """Attach selected native values to the existing case/local-time clock."""
    labels, local = (playback.read(k) for k in ("caseNumber","caseLocalTime"))
    if np.any(np.diff(labels)<0) or not np.array_equal(np.unique(labels),np.arange(1,len(sources)+1)):
        raise ValueError("Source order does not match playback cases")
    pieces = []
    for i, source in enumerate(sources, 1):
        values = np.asarray(select(source,i))
        dt = np.diff(source.time)
        if (values.shape[-1:] != (source.n,) or not np.all(np.isfinite(values))
                or np.any(dt<0) or np.any(np.diff(values,axis=-1)[...,dt==0]!=0)):
            raise ValueError(f"Missing, unordered or distinct duplicate-timestamp samples in case {i}")
        keep = np.r_[dt>0,True]
        np.testing.assert_array_equal(source.time[keep],local[labels==i])
        pieces.append(values[...,keep])
    return np.concatenate(pieces,axis=-1)
