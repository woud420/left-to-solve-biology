"""Exact maximum tanglegram crossing numbers through order twelve."""
from functools import lru_cache
from math import prod
import json
import sys
import time

import numpy as np



@lru_cache(maxsize=None)
def shapes(n):
    if n==1:
        return ((),)
    found=[]
    for a in range(1,n//2+1):
        b=n-a
        for first in shapes(a):
            for second in shapes(b):
                if a<b or first<=second:
                    found.append((first,second))
    return tuple(found)


def canonical_labels(shape):
    current=iter(range(100))
    def fill(node):
        return tuple(fill(x) for x in node) if node else next(current)
    return fill(shape)


def layouts(tree):
    if isinstance(tree,int):
        yield (tree,)
        return
    a,b=tree
    for left in layouts(a):
        for right in layouts(b):
            yield left+right
            yield right+left


def root_fixed_layouts(tree):
    left,right=tree
    for a in layouts(left):
        for b in layouts(right):
            yield a+b


def right_trees(n):
    """Every rooted binary tree on fixed labels; each row lists its split masks."""
    current=np.empty((1,0,2),dtype=np.uint16)
    for leaves in range(1,n):
        count=len(current)
        grow=np.empty((count*(2*leaves-1),leaves,2),dtype=np.uint16)
        new_leaf=np.uint16(1<<leaves)
        for j in range(2*leaves-1):
            dst=grow[j*count:(j+1)*count]
            position=(np.full(count,1<<j,dtype=np.uint16) if j<leaves
                      else current[:,j-leaves,0]|current[:,j-leaves,1])
            dst[:,-1,0]=position
            dst[:,-1,1]=new_leaf
            marked=(current & position[:,None,None])==position[:,None,None]
            dst[:,:-1,:] = current | (marked.astype(np.uint16)*new_leaf)
        current=grow
        expected=prod(range(1,2*leaves,2))
        if len(current)!=expected:
            raise ArithmeticError(f"wrong count for {leaves+1} leaves")
    return current


def pair_tables(n):
    masks=np.arange(1<<n,dtype=np.uint16)
    bits=((masks[:,None]>>np.arange(n,dtype=np.uint16))&1).astype(np.int16)
    counts=bits.sum(axis=1,dtype=np.int16)
    order=np.tril(np.ones((n,n),dtype=np.int16),k=-1)
    inversion=bits@order@bits.T
    products=counts[:,None]*counts[None,:]
    costs=np.minimum(inversion,products-inversion).astype(np.uint8)
    return bits,costs


def scores(masks,remap,cost):
    ranks=remap[masks]
    return np.sum(cost[ranks[:,:,0],ranks[:,:,1]],axis=1,dtype=np.uint8)


def decode(masks,leaf_set):
    if leaf_set.bit_count()==1:
        return leaf_set.bit_length()-1
    pairs=[(int(a),int(b)) for a,b in masks if int(a)|int(b)==leaf_set]
    if len(pairs)!=1:
        raise ArithmeticError("split masks are not a rooted binary tree")
    a,b=pairs[0]
    if not a or not b or a&b:
        raise ArithmeticError("invalid child masks")
    return (decode(masks,a),decode(masks,b))


def number_direct(left,right):
    best=10_000
    for a in layouts(left):
        for b in layouts(right):
            ranks={j:i for i,j in enumerate(b)}
            c=sum(ranks[i]>ranks[j] for p,i in enumerate(a) for j in a[p+1:])
            best=min(best,c)
    return best


def layout_symmetries(shape):
    """Lexicographic comparisons sufficient for a representative under the swaps."""
    comparisons=[]
    def descend(node,first):
        if not node:
            return 1
        a,b=node
        left=descend(a,first)
        right=descend(b,first+left)
        if a==b:
            assert left==right
            comparisons.append((np.arange(first,first+left),
                                np.arange(first+left,first+left+right)))
        return left+right
    descend(shape,0)
    return sorted(comparisons,key=lambda item:len(item[0]))


def label_packing(bits,n):
    sizes=bits.sum(axis=1,dtype=np.uint64)
    row=np.left_shift(np.uint64(1),sizes)
    pack=[]
    group=64//n
    for first in range(0,n,group):
        lanes=bits[:,first:first+group].astype(np.uint64)*row[:,None]
        shifts=n*np.arange(lanes.shape[1],dtype=np.uint64)
        pack.append((lanes<<shifts).sum(axis=1,dtype=np.uint64))
    return pack


def right_profiles(masks,pack,n):
    flattened=masks.reshape(len(masks),-1)
    levels=[np.bitwise_or.reduce(item[flattened],axis=1) for item in pack]
    labels=np.empty((len(masks),n),dtype=np.uint16)
    group=64//n
    for i in range(n):
        labels[:,i]=(levels[i//group]>>(n*(i%group)))&((1<<n)-1)
    return labels


def canonical_pool(profiles,swaps):
    keep=np.ones(len(profiles),dtype=bool)
    for left,right in swaps:
        if len(left)==1:
            keep &= profiles[:,left[0]]<=profiles[:,right[0]]
        else:
            better=np.zeros(len(profiles),dtype=bool)
            same=np.ones(len(profiles),dtype=bool)
            for a,b in zip(left,right):
                x,y=profiles[:,a],profiles[:,b]
                better |= same&(x<y)
                same &= x==y
            keep &= better|same
    return np.flatnonzero(keep).astype(np.int32)


SEEDS = {
    9: (((0, (1, 2)), ((3, (4, 5)), (6, (7, 8)))),
        (((0, (4, 7)), ((1, 6), 5)), ((2, 3), 8))),
    10: (((0, 1), (((2, 3), (4, 5)), ((6, 7), (8, 9)))),
         ((((0, 9), 3), (4, 6)), (((1, 5), 7), (2, 8)))),
    11: (((0, (1, 2)), ((3, (4, 5)), ((6, 7), (8, (9, 10))))),
         ((((0, 10), 5), (((2, 7), 3), 8)), (((1, 9), 4), 6))),
}


@lru_cache(None)
def tables(n):
    return pair_tables(n)


@lru_cache(None)
def split_plans(n):
    whole = (1<<n)-1
    _,cost = tables(n)
    plans = []
    for a in range(1,whole,2):
        b = whole^a
        s,t = a.bit_count(),b.bit_count()
        if t>s:
            a,b,s,t = b,a,t,s
        plans.append((a,b,s,t,int(cost[a,b])))
    return plans


@lru_cache(None)
def distribution(n):
    if n == 1:
        return np.array([1],dtype=np.int64)
    values=np.zeros(n*(n-1)//2+1,dtype=np.int64)
    for _,_,s,t,root_cost in split_plans(n):
        children=np.convolve(distribution(s),distribution(t))
        values[root_cost:root_cost+len(children)] += children
    if int(values.sum()) != prod(range(1,2*n-2,2)):
        raise ArithmeticError("incorrect count from the root-partition recurrence")
    return values


@lru_cache(None)
def bucketed(n):
    rows = right_trees(n)
    _,costs = tables(n)
    counts = costs[rows[:,:,0],rows[:,:,1]].sum(axis=1,dtype=np.uint8)
    buckets = tuple((int(score),rows[counts==score]) for score in np.unique(counts))
    reference=distribution(n)
    if any(len(bucket)!=int(reference[score]) for score,bucket in buckets):
        raise ArithmeticError("two constructions disagree on the right-tree score counts")
    return buckets


@lru_cache(None)
def embedding(mask):
    labels=[i for i in range(mask.bit_length()) if mask>>i&1]
    local,_=tables(len(labels))
    weights=np.uint16(1)<<np.array(labels,dtype=np.uint16)
    return local.astype(np.uint16) @ weights


def combine(left,right,a,b,small_score,root_score,large_scores,chunk):
    m=left.shape[1]+right.shape[1]+1
    length=min(len(right),chunk)
    for j in range(0,len(right),length):
        r = right[j:j+length]
        batch_size=max(1,chunk//len(r))
        for i in range(0,len(left),batch_size):
            l = left[i:i+batch_size]
            output = np.empty((len(l),len(r),m,2),dtype=np.uint16)
            output[:,:,:l.shape[1],:] = l[:,None,:,:]
            output[:,:,l.shape[1]:-1,:] = r[None,:,:,:]
            output[:,:,-1,0] = a
            output[:,:,-1,1] = b
            scores=np.repeat(large_scores[i:i+batch_size]+small_score+root_score,len(r))
            yield output.reshape(-1,m,2),scores


def recursive_batches(n,minimum,chunk=64000):
    if n<=9:
        for score,rows in bucketed(n):
            if score>=minimum:
                for i in range(0,len(rows),chunk):
                    part = rows[i:i+chunk]
                    yield part,np.full(len(part),score,dtype=np.uint8)
        return
    for a,b,s,t,root_score in split_plans(n):
        right_map=embedding(b)
        left_map=embedding(a)
        for small_score,small in bucketed(t):
            need=max(0,minimum-root_score-small_score)
            if need>=len(distribution(s)) or not distribution(s)[need:].any():
                continue
            right=right_map[small]
            for left,large_scores in recursive_batches(s,need,chunk):
                yield from combine(left_map[left],right,a,b,small_score,
                                   root_score,large_scores,chunk)


WITNESSES = dict(SEEDS)


WITNESSES[8] = (
    (((0,1),(2,3)),((4,5),(6,7))),
    (((0,7),(3,4)),((1,5),(2,6))),
)


WITNESSES[12] = (
    (((5,(2,9)),(3,(4,8))),((1,(0,10)),(6,(7,11)))),
    (((11,2),(10,8)),(((7,4),(5,1)),((9,6),(0,3)))),
)


def leaf_count(tree):
    if isinstance(tree,int):
        return 1
    return sum(leaf_count(x) for x in tree)


def interval_splits(tree, first=0):
    if isinstance(tree,int):
        return []
    mid=first+leaf_count(tree[0])
    end=mid+leaf_count(tree[1])
    return [(first,mid,end)]+interval_splits(tree[0],first)+interval_splits(tree[1],mid)


def direction_table(bits):
    counts = bits.sum(axis=1,dtype=np.int16)
    order = np.tril(np.ones((bits.shape[1],bits.shape[1]),dtype=np.int16),k=-1)
    inversions = bits @ order @ bits.T
    return 2*inversions > counts[:,None]*counts[None,:]


def right_prefixes(masks, swap, packed_bits, counts, n):
    left,right=masks[:,:,0],masks[:,:,1]
    flipped=swap[left,right]
    packed = np.where(flipped, packed_bits[left]*counts[right], packed_bits[right]*counts[left])
    ranks=(packed.sum(axis=1,dtype=np.uint64)[:,None] >> (4*np.arange(n,dtype=np.uint64))) & 15
    placements=np.uint16(1)<<ranks.astype(np.uint16)
    prefix = np.zeros((len(masks),n+1),dtype=np.uint16)
    prefix[:,1:] = np.bitwise_or.accumulate(placements,axis=1)
    if not np.all(prefix[:,-1] == (1<<n)-1):
        raise ArithmeticError("out-of-range or repeated right leaf rank")
    return prefix


def fixed_right_scores(prefix, triples, cost):
    starts,mids,ends=triples.T
    right_ranks_left = prefix[:,mids]^prefix[:,starts]
    right_ranks_right = prefix[:,ends]^prefix[:,mids]
    return cost[right_ranks_left,right_ranks_right].sum(axis=1,dtype=np.uint8)


def buffered_right_trees(n,threshold,chunk=64000):
    buffer=np.empty((chunk,n-1,2),dtype=np.uint16)
    fill=0
    for part,_ in recursive_batches(n,threshold,chunk):
        start=0
        while start<len(part):
            amount=min(chunk-fill,len(part)-start)
            buffer[fill:fill+amount]=part[start:start+amount]
            fill+=amount
            start+=amount
            if fill==chunk:
                yield buffer
                fill=0
    if fill:
        yield buffer[:fill]


def layout_weights(shape,n):
    left=canonical_labels(shape)
    orders=np.array(list(root_fixed_layouts(left)),dtype=np.int32)
    if len(orders)!=(1<<(n-2)):
        raise ArithmeticError("missing root-fixed layouts")
    weights=np.empty_like(orders,dtype=np.uint16)
    weights[np.arange(len(orders))[:,None],orders]=np.uint16(1)<<np.arange(n,dtype=np.uint16)
    return left,weights


def score_layout(trees,weights,bits,cost):
    if len(trees) >= 64:
        ranks=(bits @ weights)[trees]
    else:
        ranks=bits[trees] @ weights
    return cost[ranks[:,:,0],ranks[:,:,1]].sum(axis=1,dtype=np.uint8)


def verify(n, verbose=False):
    start=time.monotonic()
    bits,cost=tables(n)
    unsigned_bits=bits.astype(np.uint16)
    left_shapes=shapes(n)
    results={8:9,9:11,10:15,11:18,12:24}
    expected_shapes={8:23,9:46,10:98,11:207,12:451}
    if len(left_shapes)!=expected_shapes[n]:
        raise ArithmeticError("wrong number of left tree shapes")
    witness=WITNESSES[n]
    if n<=11:
        seed=number_direct(*witness)
    else:
        # The root-fixed left witness has a different label traversal.
        witness_splits = right_splits(witness[1],n)
        seed=min(int(scores(witness_splits,direct_ranks(left_order,bits),cost)[0])
                 for left_order in layouts(witness[0]))
    if seed!=results[n]:
        raise ArithmeticError("the seed does not attain the stipulated lower bound")
    maximum=seed
    arrangements=[]
    for shape in left_shapes:
        left,orderings=layout_weights(shape,n)
        group=leaf_count(left[0])
        swaps=layout_symmetries(shape)
        swap_key=tuple((int(a[0]),len(a)) for a,_ in swaps)
        splits=np.array(interval_splits(left),dtype=np.int32)
        arrangements.append((left,orderings,group,swaps,swap_key,splits))

    rotations={}
    for cut in range(1,n//2+1):
        order=tuple(range(cut,n))+tuple(range(cut))
        remap=direct_ranks(order,bits)
        rotations[cut]=cost[remap[:,None],remap]
    flip=direction_table(bits)
    packed_bits=(bits.astype(np.uint64) << (4*np.arange(n,dtype=np.uint64))).sum(axis=1)
    counts=bits.sum(axis=1,dtype=np.uint64)
    max_by_size=[0]+[int(np.flatnonzero(distribution(k))[-1]) for k in range(1,n)]
    labels=label_packing(bits,n)
    expected=int(distribution(n)[seed+1:].sum())
    visited=checked=0
    for index,batch in enumerate(buffered_right_trees(n,seed+1)):
        visited+=len(batch)
        a,b=batch[:,:,0],batch[:,:,1]
        gates={k: table[a,b].sum(axis=1,dtype=np.uint8) > maximum
               for k,table in rotations.items()}
        possible=np.logical_or.reduce(tuple(gates.values()))
        if not np.any(possible):
            continue
        batch=batch[possible]
        gates={k:gate[possible] for k,gate in gates.items()}
        prefix=right_prefixes(batch,flip,packed_bits,counts,n)
        for cut,allowed in gates.items():
            root_bound=cost[prefix[:,cut],prefix[:,n]^prefix[:,cut]]
            allowed &= root_bound+max_by_size[cut]+max_by_size[n-cut]>maximum
        groups={cut for cut,gate in gates.items() if np.any(gate)}
        if not groups:
            continue
        tags=right_profiles(batch,labels,n)
        swappable={}
        for left,orderings,group,swaps,key,triples in arrangements:
            if group not in groups:
                continue
            if key not in swappable:
                swappable[key]=canonical_pool(tags,swaps)
            pool=swappable[key]
            pool=pool[gates[group][pool]]
            pool=pool[fixed_right_scores(prefix[pool],triples,cost)>maximum]
            if not len(pool):
                continue
            checked+=len(pool)
            best=np.full(len(pool),n*(n-1)//2,dtype=np.uint8)
            for ordering in orderings:
                best=np.minimum(best,score_layout(batch[pool],ordering,unsigned_bits,cost))
                keep=best>maximum
                pool,best=pool[keep],best[keep]
                if not len(pool):
                    break
            if len(pool):
                i=int(best.argmax())
                maximum=int(best[i])
                witness=left,decode(batch[pool[i]],(1<<n)-1)
        if verbose and (index+1)%100==0:
            print(f"{visited}/{expected} high-score right trees; maximum {maximum}; "
                  f"{time.monotonic()-start:.1f}s",file=sys.stderr,flush=True)
    if visited!=expected:
        raise ArithmeticError("incorrect number of generated above-threshold right trees")
    return {"leaves":n,"maximum":maximum,"right_trees":int(distribution(n).sum()),
            "above_identity_threshold":visited,"layout_checks":checked,"witness":witness}


def direct_ranks(order,bits):
    rank=np.empty(len(order),dtype=np.uint16)
    rank[list(order)]=np.arange(len(order),dtype=np.uint16)
    return bits.astype(np.uint16) @ (np.uint16(1)<<rank)


def right_splits(tree,n):
    pairs=[]
    def visit(t):
        if isinstance(t,int):
            return 1<<t
        a,b=visit(t[0]),visit(t[1])
        pairs.append((a,b))
        return a|b
    full=visit(tree)
    if full!=(1<<n)-1 or len(pairs)!=n-1:
        raise ArithmeticError("invalid right witness")
    return np.array([pairs],dtype=np.uint16)


if __name__=="__main__":
    result=verify(int(sys.argv[1]) if len(sys.argv)>1 else 12,True)
    print(json.dumps(result))
    print(json.dumps({"interval":[str(result["maximum"]),str(result["maximum"])]}))
