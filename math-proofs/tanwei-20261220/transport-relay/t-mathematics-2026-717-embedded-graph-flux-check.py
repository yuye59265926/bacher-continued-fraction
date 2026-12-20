"""Exact author algebra checks for #717/A240."""
from fractions import Fraction as F
from importlib.util import spec_from_file_location,module_from_spec
from pathlib import Path
import sys
try:
    import t_tool_2026_embedded_graph_flux as t
except ModuleNotFoundError:
    name="t_tool_2026_embedded_graph_flux"
    spec=spec_from_file_location(name,
        Path(__file__).with_name("t-tool-2026-embedded-graph-flux.py"))
    t=module_from_spec(spec)
    sys.modules[name]=t
    spec.loader.exec_module(t)


def main():
    square=((0,1,4),(1,2,4),(2,3,4),(3,0,4))
    x=t.electrical(4,square,(1,0,-1,0))
    assert x.energy==4 and x.currents==(F(1,2),F(1,2),F(-1,2),F(-1,2))
    x=t.electrical(4,((0,1,None),)+square[1:],(1,-1,0,0))
    assert x.energy==12 and x.currents==(0,-1,-1,-1)
    x=t.electrical(2,((0,1,None),),(1,-1))
    assert x.energy is None and x.bad_components==((0,),(1,))
    # Crossing understood as a vertex creates a two-edge conducting path.
    star=tuple((i,4,4) for i in range(4))
    assert t.electrical(5,star,(1,0,-1,0,0)).energy==8
    assert t.electrical(4,((0,1,8),(2,3,8)),(1,0,-1,0)).energy is None
    # Internal sources on first square edge: parallel paths R=6 and R=10.
    pieces=((0,1,F(1,4)),)
    normal=t.edge_moments(1,pieces,())
    w=t.edge_moments(1,pieces,((F(1,2),1),))
    assert (w.resistance,w.first,w.second,w.source)==(4,2,2,1)
    E=((0,1,w),(1,2,normal),(2,3,normal),(3,0,normal))
    y=t.quadratic_edges(4,E,(0,0,-1,0))
    assert y.energy==F(15,4)
    assert y.entrances==(F(-3,8),F(5,8),F(-3,8),F(-3,8))
    assert y.exits==(F(5,8),F(5,8),F(-3,8),F(-3,8))
    # Single edge with two interior atoms: classical one-dimensional flux.
    w=t.edge_moments(1,((0,1,1),),((F(1,4),1),(F(3,4),-1)))
    y=t.quadratic_edges(2,((0,1,w),),(0,0))
    assert y.energy==F(1,2) and y.entrances==y.exits==(F(0),)
    E=((0,1,4),(2,1,6),(3,1,None))
    assert t.tree_power(4,E,(1,-1,0,0),p=3)==(F(4),(1,0,0))
    assert t.tree_power(4,E,(0,-1,0,1),p=3)==(None,(0,0,1))
    print("PASS exact parallel paths, infinite resistance bypass/cut, crossing "
          "countercontrol, two internal-source cases and p=3 tree")
    
if __name__=="__main__":
    main()
