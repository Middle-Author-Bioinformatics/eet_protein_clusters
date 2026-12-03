"""Select real sequence edges while preserving threshold-graph connectivity."""
from collections import defaultdict


class BalancedEdges:
    """Descending-identity Kruskal forest plus each endpoint's strongest k edges.

    The maximum spanning forest preserves connected components not just at the
    export cutoff, but at any higher identity cutoff. No links are invented.
    Memory is bounded by (k+1)*N selected edges, independent of dense input E.
    """
    def __init__(self, nodes, neighbors=5):
        if neighbors<1:raise ValueError('Sequence neighbors must be >=1')
        self.parent={n:n for n in nodes};self.size={n:1 for n in self.parent}
        self.neighbors=neighbors;self.degree=defaultdict(int);self.kept=[]
        self.last=101.;self.eligible=0;self.backbone=0

    def find(self,node):
        while self.parent[node]!=node:
            self.parent[node]=self.parent[self.parent[node]];node=self.parent[node]
        return node

    def add(self,edge):
        a,b=edge['source'],edge['target'];identity=edge['identity_percent']
        if identity>self.last:raise ValueError('Balanced edges require descending identity order')
        if a==b or a not in self.parent or b not in self.parent:raise ValueError('Invalid balanced-network endpoint')
        self.last=identity;self.eligible+=1
        x,y=self.find(a),self.find(b);backbone=x!=y
        if backbone:
            if self.size[x]<self.size[y]:x,y=y,x
            self.parent[y]=x;self.size[x]+=self.size[y];self.backbone+=1
        strongest=self.degree[a]<self.neighbors or self.degree[b]<self.neighbors
        for p in (a,b):
            if self.degree[p]<self.neighbors:self.degree[p]+=1
        if backbone or strongest:self.kept.append((edge,backbone))

    def finish(self,maximum=0):
        if maximum and maximum<self.backbone:
            raise ValueError(f'--sequence-max-edges {maximum} is too small to preserve connectivity; use at least {self.backbone} or 0')
        capped=bool(maximum and len(self.kept)>maximum)
        extras=maximum-self.backbone if capped else len(self.kept)
        selected=[]
        for edge,backbone in self.kept:
            if backbone or extras>0:
                selected.append(edge)
                if not backbone:extras-=1
        return selected,dict(eligible_edges=self.eligible,backbone_edges=self.backbone,
                             components=len(self.parent)-self.backbone,neighbors=self.neighbors,
                             sparsified=len(selected)<self.eligible,truncated=capped)
