"""Trusted local recipe runner for a dedicated Live Viewer session."""
from pathlib import Path
import math,re,hashlib,json,sys,time
here=Path(__file__).resolve().parent
root=here.parents[1]
sys.path.insert(0,str(root.parent/'live-pilot'))
import mcp_client

def call(op,**kwargs):
    return mcp_client.mcp_call('viewer_'+op,kwargs)[0]

def validate(d):
    def keys(obj, fields):
        return isinstance(obj,dict) and set(obj)==set(fields.split())

    def number(v):
        return type(v) in (int,float) and math.isfinite(v)

    def label(v):
        return isinstance(v,str) and bool(v.strip())

    if (not keys(d,'version mode load compare camera playback hud units panels')
            or type(d['version']) is not int or d['version']!=1
            or d['mode'] not in ('physical time','parameter scan')):
        raise ValueError('Unsupported recipe')
    m=d['load']
    if (not keys(m,'files className overrides stopTime stepSize tolerance')
            or not label(m['className']) or not isinstance(m['files'],list)
            or not m['files'] or not all(map(label,m['files']))
            or len(set(m['files']))!=len(m['files'])
            or any(not number(m[k]) or m[k]<=0 for k in ('stopTime','stepSize','tolerance'))
            or m['stepSize']>m['stopTime']):
        raise ValueError('Invalid model settings')
    for params in (m['overrides'],d['compare']):
        if not isinstance(params,dict) or not params or not all(label(k) and number(v) for k,v in params.items()):
            raise ValueError('Expected finite numeric controls')
    if not d['compare'].keys()<=m['overrides'].keys() or m['overrides']=={**m['overrides'],**d['compare']}:
        raise ValueError('Change an explicit baseline control')
    c,t=d['camera'],d['playback']
    if (not keys(c,'view frame zoom') or c['view']!='side' or c['frame']!='stationary'
            or not number(c['zoom']) or c['zoom']<=0 or not keys(t,'time play speed repeat')
            or not number(t['time']) or not 0<=t['time']<=m['stopTime']
            or not number(t['speed']) or t['speed']<=0
            or any(type(t[k]) is not bool for k in ('play','repeat'))):
        raise ValueError('Invalid view or playback')
    units=d['units']
    if (not isinstance(units,dict) or not all(label(k) and label(v) for k,v in units.items())
            or not isinstance(d['panels'],list) or not 1<=len(d['panels'])<=2
            or not isinstance(d['hud'],list) or not d['hud']):
        raise ValueError('Expected units, panels and HUD')
    for panel in d['panels']:
        if (not (keys(panel,'y') or keys(panel,'x y')) or not isinstance(panel['y'],list)
                or not panel['y'] or any(not label(n) or n not in units for n in panel['y'])
                or ('x' in panel and (not label(panel['x']) or panel['x'] not in units))):
            raise ValueError('Invalid panel or missing unit')
    for h in d['hud']:
        if not keys(h,'channel label') or not label(h['label']) or not label(h['channel']) or h['channel'] not in units:
            raise ValueError('Invalid HUD or missing unit')


def replay(name):
    if not re.fullmatch('[a-zA-Z0-9_-]+',name):
        raise ValueError('Use a recipe stem')
    recipe=json.loads((here/(name+'.json')).read_text(encoding='utf8'))
    validate(recipe)
    load=dict(recipe['load'])
    sources={}
    for f in load['files']:
        path=(root/f).resolve(strict=True)
        if Path(f).anchor or not path.is_file() or not path.is_relative_to(root) or path.suffix!='.mo':raise ValueError(f)
        sources[f]=hashlib.sha256(path.read_bytes()).hexdigest()
    load['files']=[str((root/f).resolve()) for f in sources]
    s=call('status')
    if s['version'] not in ('0.6.0-inspection','0.7.0-measurements') or s['connectedClients']!=1 or Path(s['libraryRoots']['Sollab']).resolve()!=root/'Sollab':
        raise RuntimeError('Expected matching library and a single browser')
    evidence=dict(recipe=recipe,sources=sources,version=s['version'])
    base=call('load',**load,compact=False)
    call('control',play=False,time=0)
    call('plot',action='clear')
    names=list(recipe['units'])
    for n in names:
        matches=call('plot',action='catalog',search=n)['channels']
        c=next(c for c in matches if c['name']==n and c['available'])
        if c['unit'] and recipe['units'][n]!=c['unit']:raise ValueError(n)
    call('plot',action='set',panels=recipe['panels'])
    baseline=call('query',variables=names)
    if baseline['runId']!=base['runId']:raise RuntimeError('Baseline changed')
    call('plot',action='pin')
    overrides={**load['overrides'],**recipe['compare']}
    current=call('set_params',variables=overrides)
    for r,params in [(base,load['overrides']),(current,overrides)]:
        if (r.get('superseded') or r['browserAck'].get('superseded') or r['browserAck']['runId']!=r['runId'] or r['browserAck']['incompleteScene']
            or r['precision']!='float64' or r['terminatedEarly'] or r['verifiedOverrides']!=params):
            raise RuntimeError('Incomplete run or incorrect overrides')
    for _ in range(100):
        state=call('plot',action='status')
        if not state['pending']:break
        time.sleep(.05)
    if (state['pending'] or not state['visible'] or state['panels']!=recipe['panels']
        or state['current']['runId']!=current['runId'] or state['reference']['runId']!=base['runId']
        or state['current']['build']!=state['reference']['build'] or not current['browserAck']['incremental']):
        raise RuntimeError('Incorrect comparison')
    camera=call('camera',**recipe['camera'])
    if camera['paneCount']!=1 or any(camera['panes'][0][k]!=recipe['camera'][k] for k in ['frame','view']):
        raise RuntimeError('Camera mismatch')
    hud=call('overlay',action='set',hud=recipe['hud'])
    if hud['runId']!=current['runId'] or hud['hudCount']!=len(recipe['hud']):raise RuntimeError('HUD')
    installed=call('overlay',action='list')
    if (hud.get('superseded') or hud.get('suspended') or hud['overlayRev']!=installed['overlayRev']
        or installed['runId']!=current['runId'] or [h['channel'] for h in installed['spec']['hud']]!=[h['channel'] for h in recipe['hud']]):
        raise RuntimeError('Overlay changed')
    evidence.update(camera=camera,baseline=baseline,base=base,current=current,state=state,hud=hud)
    evidence['play']=call('control',**recipe['playback'])
    final=call('status')
    if (final['connectedClients']!=1 or final['activeRunId']!=current['runId']
        or final['serverSessionId']!=s['serverSessionId'] or not final['sollabInSync']
        or any(evidence['play']['playing' if k=='play' else k]!=v for k,v in recipe['playback'].items())):
        raise RuntimeError('Session or playback mismatch')
    return evidence

if __name__=='__main__':
    print(replay(sys.argv[1])['current']['runId'])
