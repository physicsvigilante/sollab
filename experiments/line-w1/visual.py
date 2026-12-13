import json, os, struct, sys
from xml.etree import ElementTree as ET
import numpy as np
from saved import here, read


def check(folder,pack=False):
    if pack:
        os.environ['SOLLAB_REPO'] = str(here.parents[1])
        sys.path.insert(0,str(here.parents[2]/'live-pilot'))
        from scene_packer import pack_scene_binary
    for name in ['BareSpring','BarePulse']:
        assert not ET.parse(folder.parent/(name+'_visual.xml')).findall('shape')
        def states(model):
            variables = json.loads((folder.parent/(model+'_info.json')).read_text())['variables']
            return [key for key,v in variables.items() if v.get('kind')=='state']
        assert states(name)==states(name[4:]) and states(name)
        xml = ET.parse(folder.parent/(name+'_init.xml'))
        assert not any(x.get('name','').startswith(('trace.','marker.','first.','second.'))
                       for x in xml.iter('ScalarVariable'))
    assert 'hidden.segment' not in (folder.parent/'PathTest_init.xml').read_text()
    errors = {}
    for model,tag,count in [('Pulse','Pulsefree',96),('Pulse','Pulsestep',96),
                             ('Spring','Springheavy',13),('Spring','Springlight',13),
                             ('PathTest','path',4)]:
        mat = folder/(tag+'.mat')
        t,y = read(mat)
        packet = mat.with_suffix('.bin')
        if pack:
            data,_,_ = pack_scene_binary(mat,folder.parent/(model+'_visual.xml'),model_meta={})
            with packet.open('xb') as f:
                f.write(data)
        data = packet.read_bytes()
        size = struct.unpack_from('<I',data)[0]
        shapes = json.loads(data[4:4+size])['shapes']
        assert len(shapes)==count
        pos = (size+11)//8*8
        assert np.array_equal(np.frombuffer(data,'<f8',len(t),pos),t)
        tiles = np.frombuffer(data,'<f4',len(t)*count*19,pos+8*len(t)).reshape(-1,count,19)
        assert np.isfinite(tiles).all()
        basis = tiles[:,:,:9].reshape(-1,3,3)
        assert np.max(abs(np.linalg.det(basis)-1))<1e-6
        assert np.max(abs(basis@basis.transpose(0,2,1)-np.eye(3)))<1e-6
        geom = {s['id']:tiles[:,i,:].astype(float) for i,s in enumerate(shapes)}
        worst = 0
        if model=='Spring':
            marker = geom['marker.boxShape']
            center = marker[:,9]+marker[:,6]*marker[:,12]/2
            worst = max(abs(center-.5-3*y('bob.s')))
        groups = {'Pulse':[('first',48),('second',48)],'Spring':[('trace',12)],'PathTest':[('curve',4)]}
        for key,n in groups[model]:
            for i in range(1,n+1):
                a = geom[f'{key}.segment[{i}].cyl']
                orange = key=='second' or (key=='trace' and i%2==0)
                assert np.all(a[:,16:19]==([239,156,70] if orange else [53,170,204]))
                assert np.allclose(a[:,13:15],.02)
                for end in [0,1]:
                    j = i-1+end
                    if key=='curve':
                        xyz = [(0,0,0),(1,0,0),(1,1,.1*t),(0,1,0),(0,1,1)][j]
                    elif key=='trace':
                        xyz = (j/n-.5+3*y(f'line.s[{j+1}]'),0,0)
                    elif key=='first':
                        xyz = (-1+j/n,250*y(f'left.s[{j+1}]'),0)
                    else:
                        xyz = (2/y('Z')*j/n,250*y(f'right.s[{j+1}]'),0)
                    for k,coord in enumerate(xyz):
                        worst = max(worst,max(abs(a[:,9+k]+end*a[:,6+k]*a[:,12]-coord)))
        assert worst<1e-7,(tag,worst)
        errors[tag] = worst
    return errors

if __name__=='__main__':
    assert __debug__ and all(x.isalnum() for x in sys.argv[1:3])
    print(check(here/'results'/sys.argv[1]/sys.argv[2],'--pack' in sys.argv))
