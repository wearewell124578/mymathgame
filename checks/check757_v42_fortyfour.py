"""Draft 42. Integer profiles and allocation of four pairs in the 44-point lemma."""
from itertools import product
from check757_v42_forty import g,parts


def assignment(p):
    # Block zero may take any two positions. Each other block may take
    # a specified position and one further internal pair.
    for q in product(range(3),repeat=4):
        if any(a not in t for a,t in zip(q,p)):continue
        if any(q.count(a)>2 for a in range(3)):continue
        if any(q.count(a)>1 and not any(t==(a,a) and b==a for b,t in zip(q,p))
               for a in [1,2]):continue
        return True
    return False


def main():
    data=parts(40,34,17)
    assert len(data)==10
    assert {tuple(y[0] for y in x) for x in data}=={
        (40,),(3,37),(10,30),(14,26),(15,25),(17,23),
        (3,3,34),(3,12,25),(3,14,23),(12,14,14)}
    for x in data:
        assert max(12*w-3*z+6 for _,_,_,w,z in x)<=45
        print(x)
    assert {tuple(y[0] for y in x) for x in parts(38,31,16)}=={(3,10,25),(10,14,14)}
    assert g(44,39,19)==25 and g(41,36,17)==106 and g(40,35,17)==47
    assert g(39,33,16)==93 and g(37,33,16)==23 and g(40,34,17)==23
    assert g(37,32,16)==-1 and g(36,30,15)==45
    assert g(39,35,17)==12 and g(35,30,15)==10
    counter=0
    for p in product([(u,v) for u in range(3) for v in range(u,3)],repeat=4):
        if min(sum(a in t for t in p) for a in range(3))>=2:
            assert assignment(p)
            counter+=1
    print('44-point profiles and assignments PASS:',counter)


if __name__=='__main__':
    if not __debug__: raise RuntimeError('Do not disable assertions.')
    main()
