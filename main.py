"""Command line entry point for cylindr."""
from analysis import CDFAnalysis
from config import Config
from plotting import Plotting
from trajectory import TrajectoryProcessor


def main(argv=None):
    config = Config(argv)
    args = config.args
    print(r'                 _  _             _        ')
    print(r'                | |(_)           | |       ')
    print(r'     ___  _   _ | | _  _ __    __| | _ __  ')
    print(r'    / __|| | | || || ||  _ \  / _` || ,__| ')
    print(r'   | (__ | |_| || || || | | || (_| || |    ')
    print(r'    \___| \__, ||_||_||_| |_| \__,_||_|    ')
    print(r'           __/ |                           ')
    print(r'          |___/                        V3.0')
    print("Please cite the paper: 10.1371/journal.pone.0279679")
    if args.replot:
        plotting = Plotting(config)
        plotting.load_plot_data(args.output_name)
        plotting.plot_cdf()
        return

    processor = TrajectoryProcessor(config)
    analysis = CDFAnalysis(config, processor)
    analysis.calculate_distances()
    analysis.cylindrical_pcf()
    plotting = Plotting(config, analysis)
    prefix = plotting.generate_filename()
    plotting.generate_cdf()
    plotting.save_plot_data(f"{prefix}_CDF_data.npz")
    plotting.save_config(prefix)
    print(f"CDF saved to {prefix}_CDF_data.npz")
    if args.save:
        analysis.save_additional_data(f"{prefix}_pair_data.npz")
    plotting.plot_cdf()


if __name__ == '__main__':
    try:
        main()
    except (ValueError, OSError) as error:
        raise SystemExit(f"cylindr: {error}") from None
