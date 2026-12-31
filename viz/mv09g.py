"""MV-09G transfer of the frozen center and high-end rule to wider intervals."""
import argparse
from pathlib import Path

from mv09g_report import report
from mv09g_sweep import ARCHIVE, OUT, sweep


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--campaign',choices=('report','pilot','all'),default='report')
    parser.add_argument('--workers',type=int,default=2)
    parser.add_argument('--output',type=Path,default=OUT)
    args=parser.parse_args()
    if args.workers<1:
        parser.error('positive worker count required')
    if args.campaign=='pilot':
        print('Trial choices only. No validation at omitted centers or on the third mesh.')
        sweep(args.output/'pilot',args.workers,pilot=True)
    elif args.campaign=='all':
        sweep(args.output,args.workers)
        report(args.output,args.output)
    else:
        report(ARCHIVE,args.output/'archive-report')


if __name__=='__main__':
    main()
