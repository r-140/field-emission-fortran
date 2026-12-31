"""MV-09E offline selection of one model pair for a sampled voltage interval."""
import argparse
from pathlib import Path

from mv09d_design import G_LIMIT, RMS_LIMIT
from mv09e_sweep import ARCHIVE, OUT, CASES, sweep
from mv09e_policy import Limits
from mv09e_report import report


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--campaign',choices=('report','replay','all'),default='report')
    parser.add_argument('--workers',type=int,default=2)
    parser.add_argument('--output',type=Path,default=OUT)
    parser.add_argument('--current',type=float,help='override all interval current tolerances')
    parser.add_argument('--conductance',type=float,default=G_LIMIT)
    parser.add_argument('--rms',type=float,default=RMS_LIMIT)
    args=parser.parse_args()
    if args.workers<1:
        parser.error('positive worker count required')
    limits=None
    if args.current is not None or args.conductance!=G_LIMIT or args.rms!=RMS_LIMIT:
        try:
            limits={name:Limits(tol if args.current is None else args.current,
                                args.conductance,args.rms) for name,(_,_,tol) in CASES.items()}
        except ValueError as ex:
            parser.error(str(ex))
    if args.campaign=='all':
        sweep(args.output,args.workers)
        report(args.output,args.output,limits,args.workers)
    else:
        folder='archive-report' if args.campaign=='report' else 'live-replay'
        report(ARCHIVE,args.output/folder,limits,args.workers if args.campaign=='replay' else None)


if __name__=='__main__':
    main()
