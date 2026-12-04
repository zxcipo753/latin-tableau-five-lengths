"""Certify independent perturbations of all ten five-length group sizes."""
from fractions import Fraction

from five_price_probe import canonical_weight, shape_test
from staircase_subdivisions import band_certificates, price_rays


def slope_floor(r,weight):
    """Lowest cost of any simple alternating row-to-column augmenting path."""
    def visit(rows,cols,score):
        row=rows[-1]
        low=0
        for col in range(r-row):
            if col in cols:
                continue
            new_score=score+weight[row,col]
            low=min(low,new_score)
            for next_row in range(r-col):
                if next_row not in rows:
                    low=min(low,visit((*rows,next_row),(*cols,col),new_score-weight[next_row,col]))
        return low
    return min(visit((i,),(),0) for i in range(r))


def main():
    r=5
    # Use the same 101 prices as the four radius calculations in five-fluid-test.md.
    known=band_certificates(r)
    _,_,rays=price_rays(r)
    prices=[(d,canonical_weight(r,d)) for d in sorted(rays)
            if d not in known and min(d)<0<max(d)]
    assert len(prices)==101
    floors={d:slope_floor(r,u) for d,u in prices}
    for h,w,expected in [
            ((1,)*5,(1,)*5,Fraction(1,49)),
            ((2,)*5,(1,)*5,Fraction(4,49)),
            ((1,2,3,4,5),(1,2,3,4,5),Fraction(1,33)),
            ((5,5,9,2,2),(5,18,17,9,6),Fraction(275,2997))]:
        surplus=shape_test(h,w,prices)
        ratios=[]
        for d,u in prices:
            shifted_demand=sum(h[i]*w[j]*(value-floors[d]) for (i,j),value in u.items())
            assert shifted_demand>0
            ratios.append(Fraction(surplus[d][0],shifted_demand))
        assert min(ratios)==expected
        print(h,w,'permitted upper area factor',1+min(ratios))


if __name__=='__main__':
    main()
