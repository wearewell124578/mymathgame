"""Exact rational checks for the changes of weights in Draft 60.
Use ordinary Python 3.10 or newer. This does not check the induction."""
from fractions import Fraction as R
from itertools import product
from math import ceil
u=R(1,20)
a=720+3*u
b=168
c=156+u
r=72+u
C=R(84)
l=5+3*u/2
A=R('128.5')
D=R('119.49')
p=R('70.5')
def w(j):
 return 0 if j==0 else 4-u+l*(j-1)
def W(d):
 return l*d-(1+5*u/2)*ceil(R(d,5))
def gain(h,E,t,rho=0):
 return b*h+c*E-a*t+r*rho
def G(n,m,t,k=0):return -gain(n,m,t,k)
S=G(3,1,1)
F=G(7,5,3,1)
old=G(8,5,3)
T=G(10,7,4)
aug=G(2,2,1)
repl=G(7,6,3)
am=aug-w(5)
ac=aug-w(4)
R0=c-3*l
def main():
 assert __debug__ and S==60+2*u and F==132+3*u and old==36+4*u and T==108+5*u
 assert T-w(5)==C and repl==48+3*u and repl-w(5)==R('23.9')
 assert aug==72+u and am==R('47.8') and ac>R('52.87')
 assert [gain(2,3,1),gain(1,3,1),gain(1,4,1),gain(3,6,2)]==[84,-84,72+u,0]
 assert [gain(4,e,2) for e in [5,6,7]]==[12-u,168,324+u]
 assert R0>R('140.82')
 cost=[0]
 for i in range(1,100):
  cost.append(max(cost[i-j]+w(j) for j in range(1,min(i,5)+1)))
  assert cost[i]==W(i)
  assert W(i)<=i*w(5)/5
 assert -46+am+R0>84
 assert R('-1.4')+gain(2,5,1)-11*l>336
 assert R('-1.4')+gain(3,2,1)-2*l>84
 assert R('52.5')-2*l>42 and R('52.5')-3*l>37
 assert R('31.2')+ac>84 and 37+am>84
 assert 28+R0>168 and 28+2*R0>252 and 28+3*R0>420 and 28+4*R0>588
 assert D-2*(168+l)+a>390
 assert D-2*(168+l)-84+gain(1,2,0)-4*l>149
 assert D+S-w(4)-2*l-84>66 and D+S-w(4)>160
 assert D-repl+w(5)-2*l>85
 for q in (1,2,3):
  assert D-repl+c*q-l*(2+2*q)>84*(1+q)
 # Removal of K and addition of two arms.
 a54=[]
 for q in [2,3]:
  for d in range(q,4):
   for j,e in product(range(8),range(2)):
    v=D+gain(4,3+q,2)-2*w(5)-l*(3*q-d-2)+w(5-d)+R0*j+e*gain(1,1,0)
    assert v>({2:86,3:227}[q])
    if v<=84*(1+e+min(2*(j+q-2),j+q-1)):a54.append((q,d,j,e))
 assert set(a54)<={(2,2,1,0),(2,3,1,0),(3,3,0,0)}
 # One arm.
 v=D+gain(6,8,3)-w(4)-6*l+w(2)
 assert v>174
 a55=[]
 for j,i in product(range(10),range(3)):
  for x,y in product(range(j+2),repeat=2):
   if x+y<=j+1 and x+2*y<=j+3 and v+j*R0+168*i<=84*(1+x+2*y):
    a55.append((j,i,x,y))
 assert set(a55)<={(0,0,0,1),(1,0,1,1),(1,0,0,2),(2,0,1,2)}
 print('small cuts',a54,a55)
 assert p+84-6*l>R('123.9') and 75+84-6*w(1)>135
 assert p+gain(4,7,2)-14*l>R('323.4')
 s=R('62.1')
 for i,e in product(range(1,6),range(1,12)):
  if s+gain(4+i,3+e,2)-l*(3*e+2)<=84*e:assert (e,i)==(1,1)
 assert s+gain(5,4,2)>84 and s+gain(3,2,1)-w(5)-l>A and s-repl-3*l>R("-1.4")
 x=p+168-10*l
 assert x>R('187.7') and x+4*l>84+2*S and x+3*l-168>R('34.9')
 x=p+12-u-7*l
 assert x>R('46.9') and x+2*l-84>R('-27')
 assert x+6*l+2*am>172 and x+6*l+2*ac>183
 assert R('-27')+gain(2,4,1)-8*l>R('172.4')
 assert R('172.4')+7*l+am>252 and R('172.4')+6*l+ac>252
 assert 84-S-w(4)>R('4.7') and 84-S-w(1)>R('19.9')
 assert p+12-u-4*l>R('62.1') and s+repl-w(5)>84
 assert 84+12-u-5*l>R('70.5')
 x=A-84-5*l
 assert x>19 and x+R0>R('159.9') and x+2*R0>R('300.67')
 assert x+2*R0+6*l-252>78
 assert A-84+2*c-4*l>336
 assert A+72+u-168-5*l>7 and A+72+u-168+ac-l>79
 assert 84-S+ac>76 and 84-S-W(3)>9
 assert A-6*l>98 and A-6*l+R0+3*l>252 and A-3*l+am>161
 assert 84-w(5)==R('59.75') and 84-w(4)>64
 assert 84-repl-2*l>R('25.69') and 84-repl-2*l+R0>166
 assert 168-W(10)==R('119.5') and 168-10*w(1)==A
 assert 168-5*l+am>168 and 168-8*l-84>R('43.39') and 168-4*l-84>61
 assert -48-3*u+2*c-7*l>168
 assert 84-w(5)+gain(3,2,1)-w(5)-l>R('126.37')
 assert 84-w(5)+gain(4,7,2)-13*l>R('317.8')
 assert 252-W(15)>R('179.24') and 252-168-W(9)+am>88
 assert 252-168-W(11)>R('31.54') and 252-168-W(8)+am>93
 assert 96-u-W(12)>38 and 96-u+am+ac-W(6)>R('168.42')
 assert 96-u-S-W(9)>-8 and 96-u-84-W(10)>R('-36.6')
 assert 168-84-W(9)>R('40.5') and 168-84-W(8)>R('45.5')
 assert A+6*w(5)/5<168 and 2*c-168==R('144.1')
 assert R(a-b-c,a)-R(11,20)==R(7,288060)
 # Additional bounds recalculated for the parameter 1/20.
 assert u==R(1,20) and l==R('5.075') and ac==R('52.875')
 assert [w(i) for i in range(1,6)]==list(map(R,['3.95','9.025','14.1','19.175','24.25']))
 assert 28+gain(2,4,1)-3*l>252 and 33+gain(2,4,1)-4*l>252
 assert R('-1.4')+84-5*l>37 and 42+84-l+am>168
 assert 65+2*R0>336 and 65+3*R0>420 and 65+4*R0>588
 assert D-2*(168+l)+720>2*(336-R0)
 assert D-repl+c-4*l>206
 assert p-3*l>55 and 84+84-6*l>137
 assert p+gain(4,7,2)-14*l==R('323.5')
 assert R('323.5')+3*l>336
 assert s+gain(5,4,2)-5*l>R('60.6')
 assert p+gain(3,2,1)-w(5)-l==R('137.125')
 assert s+gain(3,2,1)-w(5)-l==R('128.725')
 assert s-repl-3*l+R0>139 and s-repl-3*l+2*R0>280
 three=p+168-10*l
 assert three==R('187.75') and three-old==R('151.55')
 assert three+2*l-168==R('29.9') and three+3*l-168==R('34.975')
 assert three+4*l-168==R('40.05') and three+5*l-168>45
 assert three+2*l-S>137 and p+168-S>178
 two=p+12-u-7*l
 assert two==R('46.925') and two+3*l-S>2
 assert -27+3*l+am>35 and -27+gain(2,5,1)-11*l>313
 assert R('172.4')+3*l+am>A+84
 assert two-R('31.2')>R('15.7')
 assert p+12-u-5*l==R('57.075') and p+12-u-4*l==R('62.15')
 assert 84+12-u-5*l==R('70.575') and s+repl-w(5)>84
 assert A-84-5*l+R0-R('31.2')>A
 assert A-84-5*l+2*R0-252>R('48.6')
 assert 84-5*l-R('31.2')>27
 assert A-6*l+R0>R('238.8') and 98-S+l>42
 assert 84-repl-2*l+2*R0>252 and 84-repl+c-l>168
 assert 168-6*l-84>R('53.5') and 168-4*l-84>R('63.6')
 assert 84-w(5)+gain(4,7,2)-9*l>336
 assert 252-W(9)>R('208.5') and 252-S-W(12)>134
 assert 96-u+2*ac-W(6)>173
 assert R(3)*w(5)/5==R('14.55') and c-R('14.55')==R('141.5')
 assert ((a-b-c)*20, (2*c-168)*20, (b+c)*20,a*20)==(7922,2882,6481,14403)
 print('critical margins',A-84+2*c-4*l-336,96-u+am+ac-W(6)-168)
 print('lower coefficient',(a-b-c)/a,'excess over 11/20',R(7,288060))
 print('PASS. Arithmetic only.')
if __name__=='__main__':main()
