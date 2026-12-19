"""Exact small-table power-jet envelope; Python standard library only.

Rows are [site, value, slope], all rational. A validated table is
interpolated by max_i(value_i + slope_i . (x-site_i)
                     + eta*sum_k |x_k-site_{ik}|**p).
Validation supplies a directed conflicting pair if it fails. Such a
pair rules out this prescribed power-support margin, not weaker
ordinary convex interpolation. For integral p >= 2 and eta > 0 only.

Example:
    python power_jet_envelope.py 3 1/2 '[[[0],0,[0]],[[1],1,[2]]]' '["1/3"]'
"""
from argparse import ArgumentParser
from fractions import Fraction as Q
import json


def _vector(x):
    return tuple(Q(t) for t in x)


class PowerJetEnvelope:
    def __init__(self, exponent, eta, records):
        p=Q(exponent)
        self.eta=Q(eta)
        if p.denominator!=1 or p<2 or self.eta<=0:
            raise ValueError("need an integer p >= 2 and eta > 0")
        self.exponent=int(p)
        self.records=tuple((_vector(x),Q(h),_vector(g)) for x,h,g in records)
        if not self.records:
            raise ValueError("need at least one record")
        self.dimension=len(self.records[0][0])
        if self.dimension<1 or any(len(v)!=self.dimension or len(g)!=self.dimension
                                   for v,_,g in self.records):
            raise ValueError("inconsistent or zero dimensions")

    def _branch(self, i, y):
        x,h,g=self.records[i]
        d=tuple(a-b for a,b in zip(y,x))
        return h+sum(a*b for a,b in zip(g,d))+self.eta*sum(abs(t)**self.exponent for t in d)

    def margin(self,i,j):
        """Target j's value minus source i's power-support prediction."""
        y,h,_=self.records[j]
        return h-self._branch(i,y)

    def conflicts(self):
        for i in range(len(self.records)):
            for j in range(len(self.records)):
                if i!=j:
                    m=self.margin(i,j)
                    if m<0:
                        yield i,j,m

    def evaluate(self, at, require_valid=True):
        """Return (max, all active indices), at one exact rational point."""
        if require_valid and next(self.conflicts(),None) is not None:
            raise ValueError("inconsistent prescribed power-support margin")
        x=_vector(at)
        if len(x)!=self.dimension:
            raise ValueError("query dimension mismatch")
        vals=[self._branch(i,x) for i in range(len(self.records))]
        h=max(vals)
        return h, tuple(i for i,v in enumerate(vals) if v==h)

    def euclidean_midpoint_lower(self):
        """Safe c with midpoint gap >= c * ||x-y||_2**p globally."""
        return self.eta/(2*self.dimension)**self.exponent


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("exponent")
    p.add_argument("eta")
    p.add_argument("records_json")
    p.add_argument("point_json",nargs="?")
    a=p.parse_args()
    try:
        obj=PowerJetEnvelope(a.exponent,a.eta,json.loads(a.records_json,parse_float=str))
        witness=next(obj.conflicts(),None)
        if witness:
            i,j,slack=witness
            print(json.dumps(dict(status="conflict",i=i,j=j,margin=str(slack))))
            return
        out=dict(status="consistent",midpoint_coefficient=str(obj.euclidean_midpoint_lower()))
        if a.point_json is not None:
            h,act=obj.evaluate(json.loads(a.point_json,parse_float=str),require_valid=False)
            out.update(value=str(h),active=act)
        print(json.dumps(out))
    except (ValueError,ZeroDivisionError) as exc:
        p.error(str(exc))


if __name__=="__main__":
    main()
