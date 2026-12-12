"""Offline checks. Never contact the viewer."""
import json
import unittest
from replay import here, validate


class Preflight(unittest.TestCase):
    def test_recipes(self):
        for name in ('ring','fog','piston'):
            validate(json.loads((here/(name+'.json')).read_text()))

    def test_invalid(self):
        for section,key,value in [('load','stepSize',0),('compare','damping',float('nan')),
                                  ('compare','damping',20),('camera','zoom',False),
                                  ('units','dissipated[2]',''),('playback','time',15),
                                  ('load','extra',1),('load','files',[])]:
            with self.subTest(key=key):
                recipe=json.loads((here/'piston.json').read_text())
                recipe[section][key]=value
                with self.assertRaises(ValueError):
                    validate(recipe)


if __name__=='__main__':
    unittest.main()
