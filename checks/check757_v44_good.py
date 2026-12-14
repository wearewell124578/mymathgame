"""Draft 44. Three-vertex interfaces in subcubic 56-vertex blocks."""
from check757_v44_local import g, profiles, sizes, tags


def main():
    assert [g(*b) for b in ((52,50,23),(51,48,22),(49,47,22),
                             (49,47,21),(48,45,21))] == [53,99,5,134,51]
    assert tags(49,47,22) == (2,7)
    assert sizes((50,46,22),2,True) == {(14,36),(25,25)}
    assert g(57,52,25) == 18
    assert sizes((57,52,25),2,True,True) == {(3,54)}
    assert sizes((59,55,26),2,True,True) == {(3,56),(14,45),(23,36),(25,34)}
    H = (55,51,24)
    assert g(*H) == 53
    assert sizes(H,2,True,True) == {
        (3,52),(10,45),(12,43),(14,41),(19,36),(21,34),(23,32),(25,30)}
    assert {p for p in profiles(H,2,True) if len(p)==2 and
            all(b[0]==3 or g(*b)>=24 for b in p)} == {
                ((3,1,1),(52,50,23)),((10,8,4),(45,43,20))}
    print("56 vertices: all interface and split profiles passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    main()
