"""Offline XY proof sheet and film from existing scene-packer boxes. No physics geometry here."""
from run import paths,jobs,scene,OmcResult,digest
import numpy as np,cv2 as cv,json,subprocess

# tag, title, interpretation, end, colour limits, (channel, display label, multiplier)
shots=[
 ('IcePulse','When does the ice begin to melt?','Temperature at left. The gauge measures liquid mass fraction.',10,'268.15    K    273.15',[('ice.T','Ice / K',1),('ice.f_liq','Melted / %',100)]),
 ('Exchange','Two bodies share heat','The cooler body has 50% more thermal capacity.',60,'293.15    K    373.15',[('a.T','Left / K',1),('b.T','Right / K',1)]),
 ('Calorimetry','Can warm water melt all the ice?','Water and ice in contact. The right gauge shows the melted fraction.',200,'263.15    K    333.15',[('water.T','Water / K',1),('ice.f_liq','Melted / %',100)]),
 ('Compression','Compression heats a sealed gas','Insulated piston under constant load. Gas length equals volume divided by area.',1,'300    K    600',[('gas.V','Volume / L',1000),('gas.T','Gas / K',1)]),
 ('Equalization','Same level, different temperatures','Two well-mixed tanks with the MSL example medium. Connection is schematic.',1.5,'293.15    K    313.15',[('level1','Left / m',1),('level2','Right / m',1),('T2','Right / K',1)]),
 ('Free','Draining through a bottom outlet','Level above the tank floor. Zero additional outlet loss.',30,None,[('tank.level','Level / m',1)]),
 ('Rise','The liquid overshoots equilibrium','The tick marks equilibrium. Tube width is exaggerated.',.4,None,[('tube.h','Height / mm',1000),('tube.v','Velocity (+ up) / mm/s',1000)]),
 ('HollowCylinder','Which path delivers more heat?','Top radial, bottom axial. Each row spans one normalized path.',380,'293.15    K    313.15',[('radial.b.Q_flow','Radial / W',-1),('axial.b.Q_flow','Axial / W',-1),('difference','Radial lead / J',1)]),
 ('Branches','When do extra paths pay off?','Plain rod above unfolded branches. Gauges show ice left, plain then branched.',9,'273.15    K    373.15',[('A','Plain / J',1),('B','Branched / J',1)]),
 ('Hammer','A 40 ms closure cancels the wave','Pressure change along the line. Each cell shows its right endpoint.',.1,'-50    kPa    +50',[('dp[20]','Outlet / kPa',.001)]),
 ('Long','A 60 ms closure leaves an echo','Same lossless line and pressure scale. Only the closure time changes.',.1,'-50    kPa    +50',[('dp[20]','Outlet / kPa',.001)])]
w,out=paths()
verified=json.loads((out/'verified.json').read_text())
film=out/'review.mp4'
frames=150
def text(x,y,s,k=.6,col=(218,225,229),weight=1):
    assert cv.getTextSize(s,cv.FONT_HERSHEY_DUPLEX,k,weight)[0][0]+x<1270,s
    cv.putText(im,s,(x,y),cv.FONT_HERSHEY_DUPLEX,k,col,weight,cv.LINE_AA)
def polygons(data):
    o=data[:,:,9:11]
    u=data[:,:,6:8]*data[:,:,12:13]
    v=data[:,:,:2]*data[:,:,13:14]/2
    return np.stack([o-v,o+u-v,o+u+v,o+v],axis=2)
gold=(100,210,253)
with subprocess.Popen(['ffmpeg','-v','error','-y','-f','rawvideo','-s','1280x720','-pix_fmt','bgr24','-r','30','-i','-','-c:v','libx264','-threads','2','-crf','16','-pix_fmt','yuv420p','-movflags','faststart',str(film)],stdin=subprocess.PIPE) as proc:
    for j,(tag,title,sub,end,scale,channels) in enumerate(shots):
        mat=out/(tag+'.mat')
        model=jobs[tag][0]
        record=json.loads((out/(tag+'.json')).read_text())
        assert digest(mat)==record['mat'] and digest(w/(model+'_visual.xml'))==record['xml']
        t,ids,data=scene(w,mat,model)
        assert end<=t[-1]+1e-10 and len(ids)==verified[tag]['shapes']
        with OmcResult(mat) as z:readouts=[(z.trajectory(k).copy()*factor,label) for k,label,factor in channels]
        poly=polygons(data)
        low=poly.min(axis=(0,1,2));high=poly.max(axis=(0,1,2))
        zoom=min(np.array([1040,352])/(high-low))
        xy=np.rint((poly-(high+low)/2)*[zoom,-zoom]+[640,370]).astype('int32')
        indices=np.searchsorted(t,np.linspace(0,end,frames-15),side='right')-1
        for i,row in enumerate(np.pad(indices,(0,15),mode='edge')):
            im=np.full((720,1280,3),(34,23,15),np.uint8)
            text(56,52,f'SOLLAB     /     THERMAL + FLUIDS      {j+1:02}   /   {len(shots)}',.55,gold)
            text(55,107,title,1.12,(245,245,245),2)
            text(56,149,sub,.64)
            text(1015,52,f't = {t[row]:.5g} s',.75,gold)
            for corners,raw in zip(xy[row],data[row]):
                if raw[12]>0 and cv.contourArea(corners)>0:
                    cv.fillConvexPoly(im,corners,tuple(int(round(v)) for v in raw[16:19][::-1]))
            for q,(series,label) in enumerate(readouts):
                text(56+q*290,610,label,.56)
                text(56+q*290,655,f'{series[row]:.5g}',.91,gold)
            if scale:
                text(948,611,scale,.61)
                im[632:649,948:1218]=np.linspace([220,136,30],[47,98,246],270).astype('uint8')
            cv.line(im,(56,688),(1220,688),(74,68,58),3)
            cv.line(im,(56,688),(56+round(1164*t[row]/end),688),gold,3)
            proc.stdin.write(im.tobytes())
    proc.stdin.close()
    assert proc.wait()==0
cap=cv.VideoCapture(str(film))
thumbs=[]
for i in range(len(shots)*frames):
    ok,im=cap.read()
    assert ok and im.shape==(720,1280,3)
    if i%frames==0:start=im[180:565].copy();change=0
    if i%frames==75:thumbs.append(cv.resize(im,(400,225),interpolation=cv.INTER_AREA))
    change=max(change,cv.absdiff(im[180:565],start).max())
    if i%frames==frames-1:assert change>25,shots[i//frames][0]
assert not cap.read()[0]
cap.release()
thumbs.append(np.zeros_like(thumbs[0]))
assert cv.imwrite(str(out/'sheet.png'),np.vstack([np.hstack(thumbs[i:i+3]) for i in range(0,len(thumbs),3)]))
print(len(shots)*frames,'frames decoded',digest(film))
