"""MV-09F sparse reference sampling, benchmark and independent midpoint audit."""
import argparse
from pathlib import Path

from mv09f_report import report
from mv09f_sweep import ARCHIVE, OUT, PLANS, benchmark, dense_extension, live


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--campaign',choices=('report','sparse','all'),default='report')
    parser.add_argument('--plan',choices=tuple(PLANS),help='sampling plan for --campaign sparse (default center_high)')
    parser.add_argument('--workers',type=int,default=2)
    parser.add_argument('--output',type=Path,default=OUT)
    args=parser.parse_args()
    if args.workers<1:
        parser.error('positive worker count required')
    if args.plan and args.campaign!='sparse':
        parser.error('--plan requires --campaign sparse')
    if args.campaign=='sparse':
        name=args.plan or 'center_high'
        print('Trial choices only. Sparse mode does not evaluate held-out voltages.')
        live(args.output/'sparse'/name,args.workers,name)
    elif args.campaign=='all':
        dense_extension(args.output,args.workers)
        benchmark(args.output,args.workers)
        live(args.output/'high',args.workers,'high')
        report(args.output,args.output)
    else:
        report(ARCHIVE,args.output/'archive-report')


if __name__=='__main__':
    main()
