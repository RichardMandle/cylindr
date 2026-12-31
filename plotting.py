"""Numerical outputs and plotting. The saved map always includes the radial origin."""
import json
import pickle
import warnings
from pathlib import Path

import numpy as np


class Plotting:
    '''
    plotting class
    '''
    def __init__(self, config, cdf_analysis=None):
        self.config = config
        self.cdf_analysis = cdf_analysis
        self.cdf = None
        self.prefix = config.args.output_name

    def generate_cdf(self):
        analysis = self.cdf_analysis
        self.cdf = analysis.cdf if analysis.cdf is not None else analysis.cylindrical_pcf()
        
        return self.cdf

    def generate_filename(self, log_scale=False, diameter=False):
        return self.prefix + ('_log' if log_scale else '') + ('_diameter' if diameter else '')

    def _settings(self):
        a = self.cdf_analysis
        t = a.traj_processor
        
        return dict(vars(self.config.args), pbc=bool(t.box_kind),
                    resolved_elements=t.element_map, actual_threads=a.threads,
                    count_both_orders=a.both, axis=t.axis.tolist(), global_S2=t.s2,
                    n_frames=a.frames, n_residues=a.n, position_unit="angstrom",
                    displacement="site[i] - COM[j]" if not a.like else "point[i] - point[j]")

    def save_plot_data(self, filename):
        a = self.cdf_analysis
        t = a.traj_processor
        extra = {}
        
        if a.exposure is not None:
            extra['exposure'] = a.exposure
            extra['cdf_bulk'] = a.counts / a.volume / a.exposure
            
        if t.director is not None:
            extra.update(director=t.director, S2=t.s2)
            
        # the original object field is retained for old notebooks. New code
        # should read config_json, which, like the numerical arrays, needs no pickle!!
        
        settings = self._settings()
        np.savez_compressed(filename, cdf=self.cdf, counts=a.counts, volume=a.volume,
                            h_edges=a.h_edges, r_edges=a.r_edges, axis=t.axis,
                            frame_indices=t.frame_indices, config=settings,
                            config_json=json.dumps(settings), **extra)

    def load_plot_data(self, filename):
        path = Path(filename)
        
        if not path.is_file():
            path = Path(str(path) + '_CDF_data.npz')
            
        with np.load(path, allow_pickle=False) as data:
            self.cdf = data['cdf']
            
            if 'h_edges' in data and 'r_edges' in data:
                self.config.args.cutoff_length = float(data['h_edges'][-1])
                self.config.args.cutoff_radius = float(data['r_edges'][-1])
            else:
                warnings.warn("<<WARNING>>: Legacy file without edges. Use the original -l and -r for replotting.")
        
        self.prefix = str(path).removesuffix('_CDF_data.npz').removesuffix('.npz')

    def save_config(self, filename):
        Path(f"{filename}.txt").write_text(
            json.dumps(self._settings(), indent=4) + '\n', encoding='utf-8')

    def plot_cdf(self):
        args = self.config.args
        if args.no_plot:
            return
        from matplotlib import colors
        from matplotlib import pyplot as plt

        data = np.concatenate((np.fliplr(self.cdf), self.cdf), axis=1) if args.diameter else self.cdf
        low = -args.cutoff_radius if args.diameter else 0
        extent = [low, args.cutoff_radius, -args.cutoff_length, args.cutoff_length]
        finite = data[np.isfinite(data)]
        
        if not finite.size:
            raise ValueError("<<ERROR>>: No finite CDF values to plot")
        vmax = args.maxi or float(np.percentile(finite, 99))
        
        if not args.maxi and vmax <= max(args.mini, 1e-10):
            peak = float(finite.max())
            vmax = peak if peak > args.mini else args.mini + 1.
        
        if vmax <= args.mini:
            raise ValueError("<<ERROR>>: Plot maximum must exceed the minimum")
            
        with plt.rc_context({'font.size': args.font_size}):
            for log_scale in (False, True):
                if log_scale:
                    if not np.any(finite > 0) or vmax <= max(args.mini, 1e-10):
                        warnings.warn("<<WARNING>>: No positive range for a log plot. Wrote the linear plot only.")
                        continue
                        
                    norm = colors.LogNorm(vmin=max(args.mini, 1e-10), vmax=vmax)
                else:
                    norm = colors.Normalize(vmin=args.mini, vmax=vmax)
                fig, ax = plt.subplots(figsize=(args.figure_size, args.figure_size), dpi=300)
                
                try:
                    im = ax.imshow(data, extent=extent, origin='lower', cmap=args.cmap,
                                   interpolation=args.interp, aspect='equal', norm=norm)
                    ax.set_xlabel(r'$x$ / Å' if args.diameter else r'$r$ / Å')
                    ax.set_ylabel(r'$h$ / Å')
                    ax.grid(color='w', linewidth=.5, alpha=.5)
                    fig.colorbar(im, ax=ax, extend='max', shrink=.7, label=r'$g(h,r)$')
                    name = self.generate_filename(log_scale, args.diameter)
                    for ext in ('pdf', 'png'):
                        fig.savefig(f"{name}_CDF.{ext}", bbox_inches='tight')
                    with open(f"{name}_CDF.fig.pickle", 'wb') as stream:
                        pickle.dump(im, stream)
                finally:
                    plt.close(fig)
