"""MV-09D independent holdout and boundary study. No change to shortcut eligibility."""
import argparse
from pathlib import Path

from mv09d_design import ARCHIVE, OUT
from mv09d_report import report
from mv09d_sweep import sweep


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--campaign',choices=('report','all'),default='report')
    parser.add_argument('--output',type=Path,default=OUT)
    parser.add_argument('--workers',type=int,default=2)
    args=parser.parse_args()
    if args.workers<1:
        parser.error('positive worker count required')
    if args.campaign=='all':
        sweep(args.output,args.workers)
        report(args.output,args.output)
    else:
        report(ARCHIVE,args.output/'archive-report')


if __name__=='__main__':
    main()
