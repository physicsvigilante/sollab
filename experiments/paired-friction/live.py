"""Load the paired friction demo in a connected Live Viewer."""
def show(call):
    model='Sollab.Examples.SharedPlank.Motion'
    run=call('load',className=model,stopTime=1.2,stepSize=.001,tolerance=1e-10)
    if run['precision']!='float64' or run['shapes']!=3:
        raise RuntimeError('Expected three shapes and full precision')
    call('camera',view='flat',zoom=1.65)
    call('control',play=False,time=.15,speed=.2,repeat=True)
    rows=[
        ('F','Applied F','N'),('f1','Teal A     1 aA = fA','N'),('f2','Purple B   2 aB = fB','N'),
        ('netDeck','Plank     3 aP = F - fA - fB','N'),
        ('contact.slip[1]','A     vP - vA','m/s'),('contact.slip[2]','B     vP - vB','m/s'),
        ('slipRateB','B     aP - aB','m/s²'),('heat[2]','Heat at B','J')]
    call('overlay',action='set',hud=[dict(channel=k,label=label,unit=unit,format='.3f') for k,label,unit in rows])
    measurement=call('measure',action='jumps',channel='f2',start=.42,end=.43,runId=run['runId'],serverSessionId=run['serverSessionId'])
    jump,=[e for e in measurement['current']['result']['events'] if e['before']>5 and e['after']<0]
    run['arrestTime']=jump['time']
    return run

if __name__=='__main__':
    import sys
    from pathlib import Path
    sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'live-pilot'))
    import mcp_client
    run=show(lambda method,**kw:mcp_client.mcp_call('viewer_'+method,kw)[0])
    print(run['runId'], 'B locks at', run['arrestTime'], 's')
