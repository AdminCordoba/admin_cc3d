# Test 
from cc3d.core.PySteppables import *

class ChangeAdhesiveValuesSteppable(SteppableBasePy):
        def __init__(self, frequency=1):
            SteppableBasePy.__init__(self, frequency)

        def start(self):
            #print(self.specs.registry.core_specs["contact"].types_specified())
            #print(self.specs.registry.core_specs["contact"].get_plugin())
            print(self.specs.registry.core_specs["contact"].spec_dict)
            print(self.specs.registry.core_specs["contact"].param_append())
            print(self.specs.registry.core_specs["contact"].param_remove())
            print(self.specs.registry.core_specs["contact"].param_new())
        
        def step(self, mcs):
            return

        def finish(self):
            return

        def on_stop(self):
            return