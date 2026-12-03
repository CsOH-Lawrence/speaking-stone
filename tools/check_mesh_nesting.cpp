#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <vector>

struct V {
    double x,y,z;
    V operator+(V b)const{return{x+b.x,y+b.y,z+b.z};}
    V operator-(V b)const{return{x-b.x,y-b.y,z-b.z};}
    V operator*(double k)const{return{x*k,y*k,z*k};}
    double axis(int a)const{return a==0?x:a==1?y:z;}
};
double dot(V a,V b){return a.x*b.x+a.y*b.y+a.z*b.z;}
V cross(V a,V b){return{a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x};}
struct Tri{V a,b,c;};
std::vector<Tri> read(const char* path){
    std::ifstream f(path,std::ios::binary);
    if(!f)throw std::runtime_error("Unreadable STL");
    f.seekg(80);uint32_t n;f.read(reinterpret_cast<char*>(&n),4);
    std::vector<Tri> out;out.reserve(n);
    for(uint32_t i=0;i<n;++i){
        float a[12];uint16_t attributes;
        f.read(reinterpret_cast<char*>(a),48);f.read(reinterpret_cast<char*>(&attributes),2);
        out.push_back({{a[3],a[4],a[5]},{a[6],a[7],a[8]},{a[9],a[10],a[11]}});
    }
    if(!f)throw std::runtime_error("Incomplete STL");
    return out;
}
double triangle_distance(V p,Tri t){
    V ab=t.b-t.a,ac=t.c-t.a,ap=p-t.a;
    double d1=dot(ab,ap),d2=dot(ac,ap);
    if(d1<=0&&d2<=0)return dot(ap,ap);
    V bp=p-t.b;double d3=dot(ab,bp),d4=dot(ac,bp);
    if(d3>=0&&d4<=d3)return dot(bp,bp);
    double vc=d1*d4-d3*d2;
    if(vc<=0&&d1>=0&&d3<=0){V q=ap-ab*(d1/(d1-d3));return dot(q,q);}
    V cp=p-t.c;double d5=dot(ab,cp),d6=dot(ac,cp);
    if(d6>=0&&d5<=d6)return dot(cp,cp);
    double vb=d5*d2-d1*d6;
    if(vb<=0&&d2>=0&&d6<=0){V q=ap-ac*(d2/(d2-d6));return dot(q,q);}
    double va=d3*d6-d5*d4;
    if(va<=0&&d4-d3>=0&&d5-d6>=0){V q=bp-(t.c-t.b)*((d4-d3)/((d4-d3)+(d5-d6)));return dot(q,q);}
    double denom=1/(va+vb+vc);V q=ap-ab*(vb*denom)-ac*(vc*denom);return dot(q,q);
}
struct Box{
    V low{1e30,1e30,1e30},high{-1e30,-1e30,-1e30};
    void add(V p){low={std::min(low.x,p.x),std::min(low.y,p.y),std::min(low.z,p.z)};high={std::max(high.x,p.x),std::max(high.y,p.y),std::max(high.z,p.z)};}
    double distance(V p)const{
        double sum=0;for(int k=0;k<3;++k){double d=std::max({low.axis(k)-p.axis(k),p.axis(k)-high.axis(k),0.0});sum+=d*d;}return sum;
    }
    bool ray(V p,V d)const{
        double lo=0,hi=1e30;
        for(int k=0;k<3;++k){double a=(low.axis(k)-p.axis(k))/d.axis(k),b=(high.axis(k)-p.axis(k))/d.axis(k);if(a>b)std::swap(a,b);lo=std::max(lo,a);hi=std::min(hi,b);}
        return hi>=lo;
    }
};
struct Node{Box bounds;int first,last,left=-1,right=-1;};
struct Tree{
    std::vector<Tri> t;std::vector<unsigned> order;std::vector<Node> nodes;
    Tree(std::vector<Tri> input):t(std::move(input)),order(t.size()){
        std::iota(order.begin(),order.end(),0);nodes.reserve(t.size()/2);build(0,int(t.size()));
    }
    int build(int first,int last){
        Node node;node.first=first;node.last=last;
        Box centroids;
        for(int i=first;i<last;++i){Tri x=t[order[i]];for(V p:{x.a,x.b,x.c})node.bounds.add(p);centroids.add((x.a+x.b+x.c)*(1.0/3));}
        int index=int(nodes.size());nodes.push_back(node);
        if(last-first<=12)return index;
        V span=centroids.high-centroids.low;int axis=span.x>span.y?(span.x>span.z?0:2):(span.y>span.z?1:2);
        int mid=(first+last)/2;
        std::nth_element(order.begin()+first,order.begin()+mid,order.begin()+last,[&](unsigned a,unsigned b){return(t[a].a.axis(axis)+t[a].b.axis(axis)+t[a].c.axis(axis))<(t[b].a.axis(axis)+t[b].b.axis(axis)+t[b].c.axis(axis));});
        nodes[index].left=build(first,mid);nodes[index].right=build(mid,last);return index;
    }
    void nearest(int at,V p,double& best)const{
        const Node& n=nodes[at];if(n.bounds.distance(p)>best)return;
        if(n.left<0){for(int i=n.first;i<n.last;++i)best=std::min(best,triangle_distance(p,t[order[i]]));return;}
        double a=nodes[n.left].bounds.distance(p),b=nodes[n.right].bounds.distance(p);
        if(a<b){nearest(n.left,p,best);nearest(n.right,p,best);}else{nearest(n.right,p,best);nearest(n.left,p,best);}
    }
    unsigned crossings(int at,V p,V d)const{
        const Node& n=nodes[at];if(!n.bounds.ray(p,d))return 0;
        if(n.left>=0)return crossings(n.left,p,d)+crossings(n.right,p,d);
        unsigned count=0;
        for(int i=n.first;i<n.last;++i){
            const Tri& x=t[order[i]];V u=x.b-x.a,v=x.c-x.a,h=cross(d,v);double a=dot(u,h);
            if(std::abs(a)<1e-12)continue;
            double inv=1/a;V s=p-x.a;double k=inv*dot(s,h);if(k<0||k>1)continue;
            V q=cross(s,u);double l=inv*dot(d,q);if(l<0||k+l>1)continue;
            if(inv*dot(v,q)>1e-9)++count;
        }
        return count;
    }
};
int main(int argc,char**argv){
    if(argc!=3){std::cerr<<"check_mesh_nesting OUTER.stl INNER.stl\n";return 2;}
    Tree outer(read(argv[1]));auto inner=read(argv[2]);
    std::vector<V> samples;samples.reserve(inner.size()*4);
    for(Tri t:inner)for(V p:{t.a,t.b,t.c})samples.push_back(p);
    auto less=[](V a,V b){return a.x!=b.x?a.x<b.x:a.y!=b.y?a.y<b.y:a.z<b.z;};
    std::sort(samples.begin(),samples.end(),less);samples.erase(std::unique(samples.begin(),samples.end(),[](V a,V b){return a.x==b.x&&a.y==b.y&&a.z==b.z;}),samples.end());
    unsigned vertices=unsigned(samples.size());
    for(Tri t:inner)samples.push_back((t.a+t.b+t.c)*(1.0/3));
    double closest=1e30;V worst{};unsigned inside=0;const V direction{1,.38196601125,.14641016151};
    for(V p:samples){double distance=1e30;outer.nearest(0,p,distance);if(distance<closest){closest=distance;worst=p;}inside+=outer.crossings(0,p,direction)%2;}
    std::cout<<"{\"vertices\":"<<vertices<<",\"face_centroids\":"<<inner.size()<<",\"samples_inside_material\":"<<inside<<",\"minimum_surface_gap_mm\":"<<std::sqrt(closest)<<",\"worst_point\":["<<worst.x<<","<<worst.y<<","<<worst.z<<"]}\n";
    return inside==0?0:1;
}
