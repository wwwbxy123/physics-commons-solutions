"""Finite checks of the triangular comparison; not a proof of asymptotics."""
import argparse
from itertools import combinations


def check(test, info):
    if not test:
        raise RuntimeError(str(info))


def lattice(n):
    a = {(i,j) for i in range(n) for j in range(n-i)}
    b = {(i,j) for i,j in a if i+j<n-1}
    boundary = {(i,j) for i,j in a if min(i,j,n-1-i-j)==0}
    return a,b,boundary


def adjacent(a,b):
    return (a[0]-b[0],a[1]-b[1]) in {(0,0),(1,0),(0,1)}


def matchings(a,b):
    if not b:
        yield {}
        return
    v=min(b)
    for m in matchings(a,b-{v}):
        yield m
        for u in sorted(a-set(m.values())):
            if adjacent(u,v):
                yield {v:u,**m}


def augment(n,m):
    a,b,x = lattice(n)
    un_a=a-set(m.values())-x
    un_b=b-set(m.keys())
    count=len(un_a)+len(un_b)
    if count==0:
        return m
    new=dict(m)
    if un_b:
        rev={u:v for v,u in m.items()}
        v=min(un_b)
        while True:
            new[v]=v
            if v not in rev:
                break
            v=rev[v]
    else:
        u=min(un_a)
        while u not in x:
            old=m[u]
            new[u]=u
            u=old
    check(len(set(new.values()))==len(new), (m,new))
    check(all(adjacent(u,v) for v,u in new.items()), (m,new))
    check(len(set(new.items())-set(m.items()))<=n, (m,new))
    check(0<count-len(a-set(new.values())-x)-len(b-set(new.keys()))<=2, (m,new))
    return augment(n,new)


def parity(m):
    p=[m[v] for v in sorted(m)]
    return sum(u>v for u,v in combinations(p,2))%2


def check_collar(n,holes,h):
    # In barycentric indices A and B have coordinate sums n-1 and n-2.
    a,b,_=lattice(n)
    lift=lambda v,k:(*v,n-k-sum(v))
    original={lift(u,1) for u in a}
    a_used=original-{lift(u,1) for u in holes}
    b_used={lift(v,2) for v in b}
    free={lift(u,1):lift(u,1).index(0) for u in holes}
    length=n
    for d in range(3):
        def indexed(j,k):
            data=[0]*3
            data[(d+1)%3]=j
            data[(d+2)%3]=k-j
            return tuple(data)
        def shift(u):
            return tuple(v+(i==d) for i,v in enumerate(u))
        start=[j for j in range(length) if free.get(indexed(j,length-1))!=d]
        end=[i+h*((v-i+h-1)//h) for i,v in enumerate(start)]
        for r in range(1,h+1):
            prev=[min(v+r-1,w) for v,w in zip(start,end)]
            curr=[min(v+r,w) for v,w in zip(start,end)]
            routed=dict(zip(prev,curr))
            a_used=set(map(shift,a_used))
            b_used=set(map(shift,b_used))
            free={shift(u):side for u,side in free.items()}
            for j in range(length):
                v=indexed(j,length-1)
                if j in routed:
                    u=indexed(routed[j],length)
                else:
                    u=shift(v)
                    check(free.pop(u)==d,(n,holes,h,d))
                check(sorted(i-j for i,j in zip(u,v))==[0,0,1],(u,v))
                check(u not in a_used and v not in b_used,(u,v))
                a_used.add(u)
                b_used.add(v)
            for j in range(length+1):
                u=indexed(j,length)
                if u not in a_used:
                    free[u]=d
            length+=1
            check(all(u[side]==0 for u,side in free.items()),free)
            check(len(free)==length and len(a_used)==len(b_used)==length*(length-1)//2,length)


def det(matrix):
    if not matrix:
        return 1
    return sum((-1)**j*x*det([row[:j]+row[j+1:] for row in matrix[1:]])
               for j,x in enumerate(matrix[0]) if x)


def check_minor(n,holes):
    a,b,_=lattice(n)
    u=sorted(a-set(holes))
    v=sorted(b)
    w={(p,q):1+(5*i+3*j)%7 for i,p in enumerate(u) for j,q in enumerate(v) if adjacent(p,q)}
    k=[[w.get((p,q),0) for q in v] for p in u]
    gram=[[int(i==j)+16*sum(row[i]*row[j] for row in k) for j in range(len(k))] for i in range(len(k))]
    full=0
    grand=0
    for m in matchings(set(u),set(v)):
        prod=1
        for q,p in m.items():
            prod*=w[p,q]
        grand+=4**len(m)*prod
        if len(m)==len(v):
            full+=prod
    check(abs(det(k))==full,(n,holes))
    check(16**len(k)*full**2<=det(gram)<=grand**2,(n,holes))


def test_augmentation(n):
    a,b,x=lattice(n)
    signs={}
    size=0
    for m in matchings(a,b):
        target=augment(n,m)
        holes=tuple(sorted(a-set(target.values())))
        check(set(holes)<=x and len(holes)==n, (n,m,target))
        check(signs.setdefault(holes,parity(target))==parity(target), (n,m))
        size+=1
    for holes in sorted(signs):
        check_minor(n,holes)
        for h in range(1,4):
            check_collar(n,holes,h)
    print(f'L={n}: {size} matchings, {len(signs)} feasible boundary sets; augmentation, signs, determinants and collars OK')


def triangle(site):
    kind,i,j=site
    return {(i+1,j),(i,j+1), (i+kind,j+kind)}


def test_tiling(n,k):
    a,b,x=lattice(n*k)
    ca,cb,_=lattice(k)
    template_a,template_b,_=lattice(n)
    assignment={}
    for kind, coarse in enumerate((ca,cb)):
        for i,j in sorted(coarse):
            tri=triangle((kind,i,j))
            by_color={(u+2*v)%3:(u,v) for u,v in tri}
            check(len(by_color)==3,tri)
            def transform(p):
                u,v=p
                return tuple((n-u-v)*x+u*y+v*z for x,y,z in zip(by_color[0],by_color[1],by_color[2]))
            for c,fine in enumerate((template_a,template_b)):
                for u,v in sorted(fine):
                    vertices=tuple(sorted(map(transform,triangle((c,u,v)))))
                    check(vertices not in assignment,vertices)
                    assignment[vertices]=((kind,i,j),(c,u,v))
    lookup={}
    for kind, vertices in enumerate((a,b)):
        for i,j in vertices:
            lookup[kind,i,j]=assignment[tuple(sorted(triangle((kind,i,j))))]
    check(len(lookup)==len(assignment)==(n*k)**2,n)
    seams=0
    for i,j in b:
        block_b,loc_b=lookup[1,i,j]
        for u,v in ((i,j),(i+1,j),(i,j+1)):
            block_a,loc_a=lookup[0,u,v]
            if block_a!=block_b:
                seams+=1
                check(loc_b==loc_a and loc_b[0]==0,(n,k,loc_a,loc_b))
                edge=triangle((1,i,j))&triangle((0,u,v))
                check(len(edge)==2,edge)
    check(seams==3*n*k*(k-1)//2,seams)
    print(f'L={n}, k={k}: {seams} microscopic seam edges; mirror compatibility OK')


def test_rows():
    cases=0
    for n in range(1,12):
        for mask in range(1<<n):
            b=[j for j in range(n) if mask & (1<<j)]
            for h in range(1,6):
                c=[i+h*((v-i+h-1)//h) for i,v in enumerate(b)]
                old=b
                for r in range(1,h+1):
                    new=[min(v+r,w) for v,w in zip(b,c)]
                    check(all(w-v in {0,1} for v,w in zip(old,new)), (n,mask,h,r))
                    check(new==sorted(set(new)) and all(0<=v<n+r for v in new), new)
                    old=new
                check(old==c,(n,mask,h,c))
                cases+=1
    print(f'{cases} collar row scenarios: rounding and disjoint edge extensions OK')


def main():
    argparse.ArgumentParser(description=__doc__).parse_args()
    test_rows()
    for n in range(1,5):
        test_augmentation(n)
    for n,k in [(1,5),(2,6),(4,5),(7,4),(11,8)]:
        test_tiling(n,k)


if __name__=='__main__':
    main()
