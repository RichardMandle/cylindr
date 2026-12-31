'''
Command-line arguments shared by the CLI and (future) GUI
'''
import argparse


def positive_int(value):
    value = int(value)
    if value < 1:
        raise argparse.ArgumentTypeError("expected a positive integer")
    return value


class Config:
    def __init__(self, argv=None):
        self.parser = argparse.ArgumentParser(
            description="Calculate a cylindrical distribution function (CDF) from MD data.",
            formatter_class=argparse.ArgumentDefaultsHelpFormatter)
        self._add_arguments()
        self.args = self.parser.parse_args(argv)
        if self.args.selection_name and self.args.selection != 'name':
            self.parser.error("-selname requires -sel name")
        if self.args.selection_element and self.args.selection != 'element':
            self.parser.error("-selelement requires -sel element")

    def _add_arguments(self):
        p = self.parser
        # The GUI sets the input names after constructing Config.
        p.add_argument('-top', '--topology', default='', help='Matching MDTraj topology')
        p.add_argument('-traj', '--trajectory', default='', help='Trajectory with whole molecules')
        p.add_argument('-o', '-O', '--output_name', default='noname', help='Output prefix or replot input')
        p.add_argument('-replot', '--replot', action='store_true', help='Read the CDF archive given by -o')
        p.add_argument('-b', '--first_frame', type=int, default=0, help='First frame, zero based')
        p.add_argument('-e', '--end_frame', type=int, help='Exclusive stop, omit for all remaining frames')
        p.add_argument('--stride', type=positive_int, default=1, help='Use every nth frame of the slice')

        s = p.add_argument_group('molecules and sites')
        s.add_argument('-mode', '--selection_mode', choices=('default', 'hybrid'), default='default',
                       help='Like sites, or a selected site relative to a neighbouring molecular COM')
        s.add_argument('-sel', '--selection', choices=('com', 'name', 'element'), default='com',
                       help='One mass-weighted point per residue')
        s.add_argument('-selname', '--selection_name', default='', help='Exact atom names, comma separated')
        s.add_argument('-selelement', '--selection_element', default='', help='Element symbols, comma separated')
        s.add_argument('--element-map', action='append', default=[], metavar='NAME=ELEMENT',
                       help='Override the element for an exact atom name. Repeat for other names')
        orders = s.add_mutually_exclusive_group()
        orders.add_argument('-sym', '--symmetric', action='store_true',
                            help='Count both orders of each pair (automatic for unlike hybrid pairs)')
        orders.add_argument('--upper-only', action='store_true',
                            help='Count i < j only, including for hybrid. This depends on residue order')

        g = p.add_argument_group('geometry and calculation')
        g.add_argument('-l', '-L', '--cutoff_length', type=positive_int, default=40, help='Axial half-length in Å')
        g.add_argument('-r', '-R', '--cutoff_radius', type=positive_int, default=20, help='Radial cutoff in Å')
        g.add_argument('-res', '--res', type=positive_int, default=4, help='Bins per Å on each axis')
        g.add_argument('-ori', '--orientation', type=str.lower, default='nem',
                       choices=('nem', 'perp1', 'perp2', 'user', 'none'),
                       help='Global nematic axis, either perpendicular, user vector or laboratory +x')
        g.add_argument('-vec', '--orientation_vector', default='0,0,0',
                       help='Signed vector for -ori user, e.g. 0,1,0')
        boundaries = g.add_mutually_exclusive_group()
        boundaries.add_argument('--pbc', dest='pbc_mode', action='store_const', const='required',
                                help='Require unit cells. By default use minimum images whenever cells are present')
        boundaries.add_argument('--no-pbc', dest='pbc_mode', action='store_const', const='off',
                                help='Use direct intermolecular distances even if unit cells are present')
        p.set_defaults(pbc_mode='auto')
        g.add_argument('--normalization', '--normalisation', choices=('mean', 'bulk'), default='mean',
                       help='Scale by map mean, or by a periodic ideal gas reference (requires valid box vectors)')
        g.add_argument('-j', '--threads', type=positive_int,
                       help='Numba workers for the pair loop. Defaults to the available pool, capped by SLURM_CPUS_PER_TASK')
        g.add_argument('-save', '--save', action='store_true',
                       help='Also stream the full pair distances to a compressed NPZ for lookup.py')

        o = p.add_argument_group('plots')
        o.add_argument('--no-plot', action='store_true', help='Write numerical outputs only')
        o.add_argument('-log', '--log_scale', action='store_true', help='Retained for compatibility. Both scales are written')
        o.add_argument('-min', '--mini', type=float, default=0., help='Colour minimum')
        o.add_argument('-max', '--maxi', type=float, default=0., help='Colour maximum, zero for automatic')
        o.add_argument('-cmap', '--cmap', default='magma', help='Matplotlib colour map')
        o.add_argument('-interp', '--interp', default='bilinear', help='Image interpolation')
        o.add_argument('-font_size', '--font_size', type=int, default=20, help='Font size')
        o.add_argument('-fig_size', '--figure_size', type=float, default=8., help='Figure size in inches')
        o.add_argument('-diameter', action='store_true', help='Mirror radius for display')
