"""Exact axial passage-time bounds for iid mean-one exponential edges on Z^2."""
from fractions import Fraction as Q
import json
import math
import sys
import time

import numpy as np


DX = (1, -1, 0, 0)
DY = (0, 0, 1, -1)
OPP = (1, 0, 3, 2)


def build(length):
    start = time.monotonic()
    middle = length//2
    coordinates = [(0,0)]*(length+1)
    steps = [0]*length
    points = {(0,0)}
    states = []
    mask = (1<<(2*(length-1)))-1

    def corner(k,limit=5):
        a, b = steps[k:k+2]
        if (a^b)<2:
            return False
        x,y = coordinates[k]
        opposite = (x+DX[b],y+DY[b])
        return (opposite not in coordinates[k+2-limit:k+limit+1]
                and steps[k+2:k+4] != [b,OPP[a]])

    def record(code,flip):
        near = [corner(middle-1),corner(middle)]
        chords = 0
        for left in range(middle+1):
            x,y = coordinates[left]
            for right in range(middle+1,length+1):
                u,v = coordinates[right]
                span = right-left
                if span<3 or span%2==0 or abs(x-u)+abs(y-v)!=1:
                    continue
                if span>5:
                    b = steps[left+1]
                    if middle<left+2 and (x+DX[b],y+DY[b])==(u,v):
                        continue
                    a = steps[right-2]
                    if middle>=right-2 and (u-DX[a],v-DY[a])==(x,y):
                        continue
                chords += 1
        children = []
        x,y = coordinates[-1]
        for d in range(4):
            if (x+DX[d],y+DY[d]) not in points:
                sub = ((code&mask)<<2)|d
                ref = ((flip&mask)<<2)|(d^(d>>1))
                children.append(min(sub,ref))
        states.append((code,DX[steps[middle]],chords+sum(near),*map(int,near),children))

    def walk(depth,px,py,code,flip):
        if depth==length:
            record(code,flip)
            return
        for d in range(4):
            nx,ny = px+DX[d],py+DY[d]
            target = (nx,ny)
            next_code = (code<<2)|d
            next_flip = (flip<<2)|(d^(d>>1))
            if next_code>next_flip or target in points:
                continue
            steps[depth] = d
            coordinates[depth+1] = target
            points.add(target)
            walk(depth+1,nx,ny,next_code,next_flip)
            points.remove(target)

    walk(0,0,0,0,0)
    n = len(states)
    codes = {code:i for i,(code,*_) in enumerate(states)}
    features = np.array([row[1:5] for row in states],dtype=np.int8)
    links = np.full((3,n),n,dtype=np.int32)
    for i,(*_,children) in enumerate(states):
        for slot,child in enumerate(children):
            j = codes[child]
            assert features[i,3]==features[j,2]
            links[slot,i] = j
    print(f"built length {length}, {n} states, {time.monotonic()-start:.2f}s",file=sys.stderr,flush=True)
    return features,links


def numerical_weights(features,x,theta):
    dx, penalty, previous, current = features.T
    base = np.power(float(x),dx.astype(float))
    inverse = 1/(1+theta+penalty)
    return base*inverse*(1+current*inverse), base*inverse*current, \
        base*inverse**2*(1+2*current*inverse),base*inverse**2*current


def multiply(w, links, v):
    y = np.empty_like(v)
    y[:,-1] = 0
    s0 = v[0,links[0]] + v[0,links[1]] + v[0,links[2]]
    s1 = v[1,links[0]] + v[1,links[1]] + v[1,links[2]]
    y[0,:-1] = w[0]*s0+w[1]*s1
    y[1,:-1] = w[2]*s0+w[3]*s1
    return y


def certify(features,links,x,theta):
    weights = numerical_weights(features,float(x),float(theta))
    v = np.ones((2,links.shape[1]+1))
    v[:,-1] = 0
    term = v.copy()
    padding = v.copy()
    for count in range(1,501):
        v = multiply(weights,links,v)
        v /= v.max()
        term = multiply(weights,links,term)
        padding += term
    v += padding*2**-24
    scale = 1 << 54
    proposal = multiply(weights,links,v)
    print("proposed ratio",float((proposal[:,:-1]/v[:,:-1]).max()),file=sys.stderr)
    positive = [list(map(int,row)) for row in np.rint(v*scale)]
    assert all(value>0 for row in positive for value in row[:-1])
    assert all(row[-1]==0 for row in positive)
    cache = {}
    exact_max = 0.0
    for i,(dx,penalty,_,active) in enumerate(features):
        key = (int(dx),int(penalty),int(active))
        if key not in cache:
            base = x**key[0]
            inverse = 1/(1+theta+key[1])
            weights = [base*inverse*(1+key[2]*inverse), base*inverse*key[2],
                       base*inverse**2*(1+2*key[2]*inverse),base*inverse**2*key[2]]
            terms = []
            for a,b in zip(weights[::2],weights[1::2]):
                denominator = math.lcm(a.denominator,b.denominator)
                terms.append((int(a*denominator),int(b*denominator),denominator))
            cache[key] = terms
        js = links[:,i]
        p,q = [sum(row[j] for j in js) for row in positive]
        for k,(f,g,d) in enumerate(cache[key]):
            lhs, rhs = f*p+g*q, positive[k][i]*d
            assert lhs<rhs, (i,k,lhs/rhs,count)
            exact_max = max(exact_max,lhs/rhs)
    transform = (x-1)/(x+1)
    assert 0<transform<1
    log_lower = sum(2*transform**(2*j+1)/(2*j+1) for j in range(48))
    lower = log_lower/theta
    print(f"verified {len(features)*2} positive-vector inequalities after {count} steps;"
          f" max ratio {exact_max:.10f}; lower {float(lower):.12f}", file=sys.stderr)
    return lower



class Strip:
    def __init__(self, widths, threshold):
        assert sum(widths)<31 and all(2<=w<=10 and w%2==widths[-1]%2 for w in widths)
        assert all(a+2<=b for a,b in zip(widths,widths[1:]))
        assert threshold>=1
        self.threshold = threshold
        self.widths = widths
        self.depth = len(widths)
        self.left = tuple((10-w)//2 for w in widths)
        self.shifts = tuple(sum(widths[:i]) for i in range(len(widths)))
        self.bits = sum(widths)
        self.low = tuple((1<<w)-1 for w in widths)
        self.footprint = tuple(m<<y for m,y in zip(self.low,self.left))
        self.reverse = tuple(np.array([int(format(m,f"0{w}b")[::-1],2)
                                       for m in range(1<<w)],dtype=np.int32) for w in widths)

    def canonical(self, keys):
        reflection = np.zeros_like(keys)
        for table, shift, mask in zip(self.reverse,self.shifts,self.low):
            reflection |= table[(keys>>shift)&mask]<<shift
        return np.minimum(keys,reflection)

    def transitions(self, keys):
        """Yield source row indexes, packed destination keys, and edge rates."""
        columns = [((keys>>shift)&low)<<left for shift,low,left
                   in zip(self.shifts,self.low,self.left)]
        bases = {}
        for move in (-1,0,1):
            base = np.zeros_like(keys)
            for c in range(self.depth-1):
                shifted = (columns[c+1]>>1) if move==1 else (columns[c+1]<<1) if move==-1 else columns[c+1]
                base |= ((shifted&self.footprint[c])>>self.left[c])<<self.shifts[c]
            bases[move] = base
        front = self.depth-1
        for y in range(self.left[front],self.left[front]+self.widths[front]):
            bit = 1<<y
            rows = np.flatnonzero(columns[front]&bit).astype(np.int32)
            if rows.size:
                position = 2*(y-self.left[front])-self.widths[front]+1
                move = int(position>self.threshold)-int(position<-self.threshold)
                next_bit = 1<<(y-move-self.left[front])
                assert next_bit<=self.low[front]
                out = bases[move][rows] | (next_bit<<self.shifts[front])
                yield rows, self.canonical(out), None

        for c,col in enumerate(columns):
            seen = [col<<1,col>>1]
            if c:
                seen.append(columns[c-1])
            if c<front:
                seen.append(columns[c+1])
            candidates = np.bitwise_or.reduce(seen,axis=0)&~col
            for y in range(self.left[c],self.left[c]+self.widths[c]):
                bit = 1<<y
                rows = np.flatnonzero(candidates&bit).astype(np.int32)
                if rows.size:
                    rates = sum(((neighbor[rows]&bit)!=0).astype(np.uint8) for neighbor in seen)
                    out = keys[rows] | ((bit>>self.left[c])<<self.shifts[c])
                    yield rows, self.canonical(out), rates

    def reachable(self):
        occupied = np.zeros(1<<(self.bits-5),dtype=np.uint32)
        seed = (1<<(self.widths[-1]//2))<<self.shifts[-1]
        seed = int(self.canonical(np.array([seed],dtype=np.int32))[0])
        occupied[seed>>5] |= np.uint32(1<<(seed&31))
        blocks = [np.array([seed],dtype=np.int32)]
        wave = blocks
        count = 1
        while wave:
            following = []
            for block in wave:
                for start in range(0,len(block),200_000):
                    cohort = block[start:start+200_000]
                    for _, destinations, _ in self.transitions(cohort):
                        words = destinations >> 5
                        bits = (destinations & 31).astype(np.uint32)
                        novel = np.unique(destinations[((occupied[words] >> bits)&1)==0])
                        if len(novel):
                            np.bitwise_or.at(occupied,novel>>5,
                                            np.left_shift(np.uint32(1),(novel&31).astype(np.uint32)))
                            count += len(novel)
                            following.append(novel)
            blocks.extend(following)
            wave = [np.concatenate(following)] if following else []
        keys = np.concatenate(blocks)
        keys.sort()
        if len(keys)!=count:
            raise ArithmeticError("state indexing does not cover the reachable set")
        rank = np.empty(len(occupied)+1,dtype=np.int32)
        rank[0] = 0
        np.cumsum(np.bitwise_count(occupied),dtype=np.int32,out=rank[1:])
        if int(rank[-1])!=count:
            raise ArithmeticError("state bitmap count disagrees with traversal")
        return keys,occupied,rank

    def generator(self):
        start = time.monotonic()
        keys,occupied,rank = self.reachable()
        n = len(keys)
        print(f"reachable {n} after {time.monotonic()-start:.1f}s",file=sys.stderr,flush=True)
        counts = np.zeros(n,dtype=np.int32)
        drift = np.zeros(n,dtype=np.uint8)
        totals = np.zeros_like(drift)
        chunk_size = 180_000
        for first in range(0,n,chunk_size):
            for row,_,rate in self.transitions(keys[first:first+chunk_size]):
                row += first
                counts[row] += 1
                if rate is None:
                    drift[row] += 1
                    totals[row] += 1
                else:
                    totals[row] += rate
        total_edges = int(np.sum(counts,dtype=np.int64))
        if n>=1<<28 or total_edges>=1<<31 or not np.all(drift>0):
            raise ArithmeticError("state or offset encoding limit exceeded")
        offsets = np.empty(n+1,dtype=np.int32)
        offsets[0] = 0
        np.cumsum(counts,dtype=np.int32,out=offsets[1:])
        del counts
        cursor = offsets[:-1].copy()
        packed = np.empty(total_edges,dtype=np.int32)
        for first in range(0,n,chunk_size):
            for src,encoded,rate in self.transitions(keys[first:first+chunk_size]):
                src += first
                pos = cursor[src]
                words = encoded>>5
                bit = np.left_shift(np.uint32(1),(encoded&31).astype(np.uint32))
                contents = occupied[words]
                if np.any((contents&bit)==0):
                    raise ArithmeticError("neighbor missing from the state set")
                delta = rank[words]+np.bitwise_count(contents&(bit-1)).astype(np.int32)
                packed[pos] = (delta<<3) | (1 if rate is None else rate)
                cursor[src] += 1
        if not np.array_equal(cursor,offsets[1:]):
            raise ArithmeticError("transition counts do not reproduce the destinations")
        print(f"generator {n} states {total_edges} transitions after {time.monotonic()-start:.1f}s",
              file=sys.stderr,flush=True)
        return offsets,packed,drift,totals


def exact_gain(v,regions,totals,drift,front_width):
    scale = 10**9
    if not np.all(np.isfinite(v)) or np.max(np.abs(v))>=1024:
        raise ArithmeticError("unbounded or nonfinite proposed potential")
    exact = np.rint(v.astype(np.float64)*scale).astype(np.int64)
    radius = int(np.max(np.abs(exact)))
    if 2*radius*int(np.max(totals))+front_width*scale >= 1<<62:
        raise ArithmeticError("integer generator accumulation could overflow")
    minimum = 1<<62
    maximum = -minimum
    for rows,arcs,head in regions:
        sums = np.add.reduceat(exact[arcs>>3]*(arcs&7),head,dtype=np.int64)
        gain = drift[rows].astype(np.int64)*scale+sums-totals[rows]*exact[rows]
        minimum = min(minimum,int(np.min(gain)))
        maximum = max(maximum,int(np.max(gain)))
    return minimum, maximum


def verify_strip(widths=(4,6,8,10), threshold=3, target=Q(462021,1000000)):
    start = time.monotonic()
    offsets,packed,drift,totals = Strip(widths,threshold).generator()
    n = len(drift)
    regions = []
    for left in range(0,n,300_000):
        right = min(n,left+300_000)
        a,b = offsets[left],offsets[right]
        regions.append((slice(left,right),packed[a:b],offsets[left:right]-a))
    del offsets
    reward = drift.astype(np.float32)
    loss = totals.astype(np.float32)
    inv = np.float32(1.0/np.max(totals))
    v = np.zeros(n,dtype=np.float32)
    w = np.empty_like(v)
    for iteration in range(1,510):
        for rows,arcs,head in regions:
            sums = np.add.reduceat(v[arcs>>3]*(arcs&7).astype(np.float32),head)
            w[rows] = v[rows]+inv*(reward[rows]+sums-loss[rows]*v[rows])
        if iteration%12==0:
            minimum = float(np.min(w-v))/float(inv)
            print(f"step {iteration}, approximate lower drift {minimum:.7f}, "
                  f"{time.monotonic()-start:.1f}s",file=sys.stderr,flush=True)
            if minimum>float(1/target):
                certified,maximum=exact_gain(w,regions,totals,drift,widths[-1])
                if certified>0 and Q(10**9,certified)<=target:
                    print(f"checked {n} exact generator inequalities: min numerator {certified}; "
                          f"max {maximum}; {time.monotonic()-start:.1f}s",
                          file=sys.stderr,flush=True)
                    return Q(10**9,certified)
        w -= w[0]
        v,w = w,v
    minimum,maximum = exact_gain(v,regions,totals,drift,widths[-1])
    if minimum<=0 or Q(10**9,minimum)>target:
        raise ArithmeticError(f"strip inequality missed target (exact gain {minimum}, maximum {maximum})")
    print(f"checked {n} exact generator inequalities: min numerator {minimum}; max {maximum}; "
          f"{time.monotonic()-start:.1f}s",file=sys.stderr,flush=True)
    return Q(10**9,minimum)


def main():
    features,links = build(13)
    lower = certify(features,links,Q(342,125),Q(311127,100000))
    del features,links
    upper = verify_strip()
    lower_text,upper_text = "0.3235","0.462021"
    if not Q(lower_text)<=lower<upper<=Q(upper_text):
        raise ArithmeticError("certified endpoints are outside the submitted interval")
    print(json.dumps({"interval":[lower_text,upper_text]}))


if __name__ == "__main__":
    main()
