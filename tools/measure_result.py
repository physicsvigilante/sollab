"""Read one unmodified OMC result. Output includes source identity and explicit units."""
import argparse
import json
from pathlib import Path
import numpy as np
from sollab_measure import Run

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('file',type=Path)
    parser.add_argument('channel')
    parser.add_argument('--unit',required=True,help='unit of the input, supplied by the experiment author')
    commands=parser.add_subparsers(dest='action',required=True)
    fit=commands.add_parser('fit')
    fit.add_argument('omega',type=float,help='rad/s')
    fit.add_argument('--cycles',type=int,default=3)
    fit.add_argument('--order',type=int,default=1)
    fit.add_argument('--floor',type=float,required=True,help='phase threshold in signal units')
    fit.add_argument('--end',type=float)
    for name in ('crossings','periods','extrema','rate','jumps'):
        p=commands.add_parser(name)
        for flag in ('--start','--end'):
            p.add_argument(flag,type=float,required=name=='rate')
        if name in ('crossings','periods'):
            p.add_argument('--event-tol',type=float,default=0.)
            p.add_argument('--method',choices=('linear','cubic'),default='linear')
            p.add_argument('--level',type=float,default=0.)
            p.add_argument('--direction',type=int,choices=(-1,1),default=1)
        if name=='rate':
            p.add_argument('--rate',help='optional derivative channel')
    args=parser.parse_args()
    options={k:v for k,v in vars(args).items() if k not in ('file','channel','unit','action')}
    try:
        run=Run(args.file)
        if args.action=='fit':
            result=run.fit(args.channel,**options)
            h=result.pop('coeff')
            result.update(real=h.real.tolist(),imag=h.imag.tolist(),amplitude=abs(h).tolist())
        elif args.action=='rate':
            result=dict(change_per_second=run.mean_rate(args.channel,**options))
        elif args.action=='jumps':
            result=dict(events=run.jumps(args.channel,**options))
        elif args.action=='extrema':
            result=run.extrema(args.channel,args.start,args.end)
        else:
            v=getattr(run,args.action)(args.channel,**options)
            result=dict(seconds=v.tolist())
            if args.action=='periods':
                result.update(mean_s=v.mean(),spread_s=np.ptp(v),frequency_Hz=1/v.mean())
        print(json.dumps(dict(file=args.file.name,sha256=run.sha256,channel=args.channel,
              input_unit=args.unit,action=args.action,options=options,rows=len(run.t),
              result=result),indent=2,allow_nan=False))
    except (OSError,ValueError,KeyError) as err:
        parser.error(str(err))

if __name__=='__main__':main()
