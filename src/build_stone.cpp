#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

struct Vec {
    float x, y, z;
    Vec operator+(Vec b) const { return {x+b.x, y+b.y, z+b.z}; }
    Vec operator-(Vec b) const { return {x-b.x, y-b.y, z-b.z}; }
    Vec operator*(float k) const { return {x*k, y*k, z*k}; }
};
float dot(Vec a, Vec b) { return a.x*b.x + a.y*b.y + a.z*b.z; }
Vec cross(Vec a, Vec b) {
    return {a.y*b.z-a.z*b.y, a.z*b.x-a.x*b.z, a.x*b.y-a.y*b.x};
}
float mix(float a, float b, float t) { return a + t*(b-a); }
float smooth(float t) {
    t = std::clamp(t, 0.0f, 1.0f);
    return t*t*(3-2*t);
}
float smooth_max(float a, float b, float radius) {
    float t = std::max(radius-std::abs(a-b), 0.0f)/radius;
    return std::max(a,b) + .25f*radius*t*t;
}
float sq(float n) { return n*n; }
float four(float n) { return sq(sq(n)); }

// Cross sections of the front silhouette and the inferred back. Front is -Y.
struct Slice { float z, left, right, front, back, y_skew; };
const std::array<Slice,19> sections{{
    {-1, -20.7f,20.7f,-15.7f,14.2f, .08f},
    {0, -20.7f,20.7f,-15.7f,14.2f, .08f},
    {1.5f,-21.1f,21.1f,-16.0f,14.8f, .08f},
    {5.4f,-20.9f,20.0f,-15.9f,15.1f, .10f},
    {9.9f,-20.5f,19.1f,-15.5f,15.0f, .13f},
    {13.9f,-19.8f,18.6f,-15.2f,14.7f, .12f},
    {18,-20.1f,17.1f,-15.0f,14.0f, .09f},
    {22.1f,-19.2f,16.8f,-14.5f,13.9f, .07f},
    {26.1f,-18.0f,16.4f,-14.0f,13.3f, .04f},
    {30.2f,-17.1f,15.1f,-13.1f,12.3f, .06f},
    {34.2f,-15.6f,13.0f,-12.1f,11.1f, .11f},
    {38.7f,-13.6f,10.9f,-10.5f,9.7f, .13f},
    {41.4f,-11.5f,7.8f,-8.7f,7.8f, .11f},
    {42.8f,-8.0f,6.5f,-7.1f,6.8f, .06f},
    {43.8f,-5.5f,5.4f,-5.8f,5.7f, .02f},
    {44.6f,-2.8f,4.2f,-4.2f,4.9f, -.06f},
    {45.2f,-.3f,2.5f,-2.9f,3.5f, -.13f},
    {45.6f,.8f,1.4f,.2f,1.1f, -.17f},
    {46.4f,.9f,1.3f,.4f,.8f, -.17f},
}};

Slice section_at(float z) {
    unsigned hi = 1;
    while (hi < sections.size()-1 && z > sections[hi].z) ++hi;
    const auto &a = sections[hi-1], &b = sections[hi];
    const auto &prev = sections[hi > 1 ? hi-2 : 0];
    const auto &next = sections[std::min(hi+1, unsigned(sections.size()-1))];
    const float dz = b.z-a.z, t = std::clamp((z-a.z)/dz, 0.0f, 1.0f);
    auto interpolate = [&](float Slice::*member) {
        float va = a.*member, vb = b.*member;
        float da = (vb-prev.*member)/(b.z-prev.z)*dz;
        float db = (next.*member-va)/(next.z-a.z)*dz;
        return mix(va, vb, t)
            + .72f*t*(1-t)*((1-t)*(da-(vb-va)) - t*(db-(vb-va)));
    };
    return {z,interpolate(&Slice::left),interpolate(&Slice::right),
        interpolate(&Slice::front),interpolate(&Slice::back),interpolate(&Slice::y_skew)};
}

float random_at(int x, int y, int z) {
    uint32_t value = uint32_t(x)*374761393u + uint32_t(y)*668265263u
        + uint32_t(z)*2147483647u + 1274126177u;
    value = (value ^ (value >> 13))*1274126177u;
    value ^= value >> 16;
    return float(value & 0xffffu)*(2.0f/65535.0f)-1.0f;
}
float noise(float x, float y, float z) {
    const int i = int(std::floor(x)), j = int(std::floor(y)), k = int(std::floor(z));
    const float u = smooth(x-i), v = smooth(y-j), w = smooth(z-k);
    return mix(mix(mix(random_at(i,j,k),random_at(i+1,j,k),u),
                   mix(random_at(i,j+1,k),random_at(i+1,j+1,k),u),v),
               mix(mix(random_at(i,j,k+1),random_at(i+1,j,k+1),u),
                   mix(random_at(i,j+1,k+1),random_at(i+1,j+1,k+1),u),v),w);
}

float carve(float u, float v, float radius_u, float radius_v) {
    return smooth(1.0f-sq(u/radius_u)-sq(v/radius_v));
}

float stone_field(Vec p, const Slice &s) {
    const float z=p.z;
    float mid_x = (s.left+s.right)*.5f;
    float mid_y = (s.front+s.back)*.5f;
    const float width = (s.right-s.left)*.5f;
    const float depth = (s.back-s.front)*.5f;
    const float local_x = (p.x-mid_x-s.y_skew*(p.y-mid_y))/width;
    const float local_y = (p.y-mid_y)/depth;
    const float face = std::sqrt(std::sqrt(four(local_x)+four(local_y)));
    if (face<.39f) return std::max((face-1)*std::min(depth,width),(z-45.48f)*.94f);
    const float nx = local_x/face;
    const float ny = local_y/face;
    const float front = smooth((-ny-.33f)*1.95f);
    const float back = std::sqrt(sq(local_x)+sq(local_y));
    float field = (mix(face, back, .29f*(1-front))-1.0f)*std::min(depth,width);
    const float cap = (z-45.47f)*.94f;
    if (std::abs(field)>7.0f) return std::max(field,cap);
    const float x=mid_x+nx*width+s.y_skew*ny*depth;
    const float y=mid_y+ny*depth;

    const float around_vents = front*carve(x+1.15f,z-23.3f,17.5f,16.0f);
    const float foot = smooth(z/2.0f);
    const float large = noise(x*.163f+8.0f,y*.142f+6.0f,z*.191f);
    const float broken = noise(x*.315f-7.1f,y*.31f+19.0f,(z-.24f*x+.10f*y)*.37f);
    const float grain = noise(x*.77f+15.0f,y*.72f+6.0f,z*.89f);
    const float fine = noise(x*1.46f,y*1.59f,z*1.77f);
    const float chips = std::abs(noise((x+y)*.33f+9.1f,(y-x)*.25f,(z+.13f*x)*.61f));

    float relief = (1.27f*large*(1-.52f*around_vents) +
              .66f*broken*(1-.55f*around_vents) +
              (.22f*grain+.092f*fine)*(1-.62f*around_vents) +
              .43f*(chips-.28f)*(1-.70f*around_vents))*mix(.36f,1.0f,foot);

    // Broad clefts cut into the sides, with short broken ledges along their rims.
    float right = smooth((nx-.44f)*2.0f);
    float left = smooth((-nx-.40f)*2.0f);
    float warp = 1.1f*large+.5f*broken;
    relief += right*(
        2.4f*carve(y-3.2f, z-17.0f+.25f*y+warp, 11.0f,3.1f)
       -1.15f*carve(y-2.8f, z-20.0f+.25f*y+warp,10.5f,2.6f)
       +1.05f*carve(y-4.3f, z-13.4f+.18f*y+warp,8.5f,2.1f)
       +2.95f*carve(y-1.1f+.16f*(z-5.9f),z-5.9f+warp*.45f,5.1f,3.2f)
       +1.23f*carve(y+5.3f,z-30.5f-.24f*y+warp,6.0f,3.4f));
    relief += left*(
        2.36f*carve(y+.1f,z-19.6f-.53f*y+warp,10.2f,3.55f)
       -1.12f*carve(y-.5f,z-23.6f-.53f*y+warp,10.2f,3.7f)
       +1.48f*carve(y+5.5f,z-8.2f-.25f*y+warp,5.5f,4.2f)
       +1.20f*carve(y-3.3f,z-33.0f+.42f*y+warp,7.2f,3.2f));
    relief += front*(
        1.90f*carve(x+7.7f,z-8.0f-.29f*x+warp,10.0f,3.40f)
       - .82f*carve(x+7.1f,z-11.15f-.29f*x+warp,8.4f,2.65f)
       +1.22f*carve(x-13.0f,z-6.4f-.24f*x+warp,7.2f,3.05f)
       + .91f*carve(x+11.0f,z-34.9f-.15f*x+warp,7.2f,4.6f));
    relief += (1.0f-front)*(
        1.60f*carve(x+6.8f,z-13.7f-.31f*x+warp,16.0f,3.1f)
       +1.16f*carve(x-2.2f,z-28.3f+.42f*x+warp,12.4f,3.5f)
       +1.14f*carve(x-1.1f,z-42.4f+.44f*y+warp*.51f,5.0f,3.3f));
    const float relief_limit = .42f*std::min(width,depth);
    return std::max(field+std::clamp(relief,-relief_limit,relief_limit),cap);
}

struct Vent { float x,z,a,b,c,s, lobe, phase; };
Vent vent(float x, float z, float a, float b, float angle, float lobe, float phase) {
    angle *= .0174532925199f;
    return {45*x,45*z,22.5f*a,22.5f*b,std::cos(angle),std::sin(angle),lobe,phase};
}
const std::array<Vent,13> vents{{
    vent(-.004f,.697f,.124f,.063f,-7,.105f,.3f),
    vent(-.152f,.660f,.130f,.062f,24,.130f,1.6f),
    vent(-.004f,.624f,.080f,.065f,4,.086f,1.1f),
    vent(.094f,.605f,.118f,.071f,65,.081f,1.2f),
    vent(-.114f,.581f,.121f,.062f,54,.116f,2.6f),
    vent(-.222f,.557f,.124f,.072f,93,.108f,.1f),
    vent(-.043f,.515f,.106f,.085f,25,.098f,2.8f),
    vent(.145f,.526f,.107f,.065f,85,.125f,4.7f),
    vent(-.177f,.445f,.125f,.097f,-22,.117f,1.2f),
    vent(-.028f,.429f,.114f,.067f,24,.132f,3.9f),
    vent(.088f,.446f,.127f,.062f,-49,.127f,3.4f),
    vent(-.083f,.329f,.119f,.069f,-48,.089f,4.3f),
    vent(.040f,.361f,.083f,.060f,50,.096f,.8f),
}};

float cavity_field(Vec p) {
    const auto [x,y,z] = p;
    const float xc = x+.50f;
    const float yc = y+1.35f-.035f*z;
    const float raw = std::sqrt(std::sqrt(four(xc/15.1f)+four(yc/(11.3f-.036f*z))));
    const float tube = (raw-1)*10.75f;
    const float dx = .77f*xc, dy = .86f*(y+2.95f-.09f*z);
    const float roof = .79f*(z + std::sqrt(dx*dx+dy*dy+.6f) - 42.5f);
    return smooth_max(tube,roof,1.20f);
}

float vent_field(Vec p, const Vent &v, float stone) {
    const float depth = p.y+13.3f;
    const float x = p.x-v.x- .043f*depth*v.c;
    const float z = p.z-v.z+ .062f*depth;
    const float u = (v.c*x+v.s*z)/v.a;
    const float w = (-v.s*x+v.c*z)/v.b;
    const float angle = std::atan2(w,u);
    const float r = std::sqrt(sq(u)+sq(w));
    const float irregular = 1.0f + v.lobe*std::sin(3*angle+v.phase)
        + .053f*std::cos(2*angle+.6f*v.phase)
        + .036f*std::sin(4*angle-v.phase);
    // Slight flare at the exposed edge, with a narrower throat behind the rim.
    const float throat = .36f*smooth((-stone+.08f)/1.56f);
    float channel = v.b*(r-irregular)+throat;
    return smooth_max(channel,p.y+.0f,.85f);
}

unsigned disabled_vents=0;
bool cavity_enabled=true;
float solid_field(Vec p, const Slice &s) {
    float stone = stone_field(p,s);
    const float cavity = smooth_max(cavity_field(p),stone+1.95f,.30f);
    float result = cavity_enabled ? smooth_max(stone, -cavity,.20f) : stone;
    if (p.y < 1.3f && p.z > 10.0f && p.z < 36.4f && std::abs(p.x)<15.5f) {
        for (unsigned i=0;i<vents.size();++i) {
            if (disabled_vents & (1u<<i)) continue;
            const Vent &v=vents[i];
            if (std::abs(p.x-v.x)<4.25f && std::abs(p.z-v.z)<4.25f) {
                const float channel = vent_field(p,v,stone);
                result = smooth_max(result,-channel,.64f);
            }
        }
    }
    return std::max(result,-p.z);
}

struct Grid {
    const Vec low{-24.023f,-18.979f,-1.027f};
    const Vec high{24.003f,18.037f,47.313f};
    float pitch;
    unsigned width, depth, height;
    std::vector<float> field;

    explicit Grid(float step) : pitch(step),
        width(unsigned(std::ceil((high.x-low.x)/step))+1),
        depth(unsigned(std::ceil((high.y-low.y)/step))+1),
        height(unsigned(std::ceil((high.z-low.z)/step))+1),
        field(width*depth*height) {
        for (unsigned k=0; k<height; ++k) {
            const float z = low.z+k*pitch;
            const Slice s = section_at(z);
            for (unsigned j=0; j<depth; ++j) {
                const float y = low.y+j*pitch;
                for (unsigned i=0; i<width; ++i) {
                    const float v = solid_field({low.x+i*pitch,y,z},s);
                    field[id(i,j,k)] = std::abs(v)<0.00018f
                        ? std::copysign(0.00018f,v) : v;
                }
            }
        }
    }
    unsigned id(unsigned i, unsigned j, unsigned k) const {
        return (k*depth+j)*width+i;
    }
    Vec point(unsigned idx) const {
        return {low.x+(idx%width)*pitch,
            low.y+(idx/width%depth)*pitch,
            low.z+(idx/(width*depth))*pitch};
    }
};

using Face = std::array<unsigned,3>;
struct Mesh {
    const Grid &grid;
    std::vector<Vec> verts;
    std::vector<Face> faces;
    std::unordered_map<uint64_t,unsigned> crossings;

    explicit Mesh(const Grid &samples) : grid(samples) {
        crossings.reserve(275000);
        const unsigned line=grid.width, layer=grid.width*grid.depth;
        const std::array<unsigned,8> offsets{0,1,line,line+1,layer,layer+1,layer+line,layer+line+1};
        const int tets[6][4]{{0,1,3,7},{0,1,5,7},{0,2,3,7},
            {0,2,6,7},{0,4,5,7},{0,4,6,7}};
        for(unsigned k=0;k+1<grid.height;++k) {
            for(unsigned j=0;j+1<grid.depth;++j) {
                for(unsigned i=0;i+1<grid.width;++i) {
                    const unsigned base = grid.id(i,j,k);
                    unsigned occupancy=0;
                    for(unsigned c=0;c<8;++c) occupancy += grid.field[base+offsets[c]]<0;
                    if (occupancy==0 || occupancy==8) continue;
                    for (const auto &t : tets)
                        tetra({base+offsets[t[0]],base+offsets[t[1]],base+offsets[t[2]],base+offsets[t[3]]});
                }
            }
        }
    }
    unsigned crossing(unsigned a, unsigned b) {
        if (b<a) std::swap(a,b);
        const uint64_t key = (uint64_t(a)<<32)|b;
        const auto match = crossings.emplace(key,unsigned(verts.size()));
        if (match.second) {
            const float fa=grid.field[a], fb=grid.field[b];
            const Vec p=grid.point(a), q=grid.point(b);
            Vec vertex = p+(q-p)*(fa/(fa-fb));
            if (fa==-p.z && fb==-q.z)
                vertex.z=0;
            verts.push_back(vertex);
        }
        return match.first->second;
    }
    void triangle(unsigned i,unsigned j,unsigned k,Vec outward) {
        if (dot(cross(verts[j]-verts[i],verts[k]-verts[i]),outward)<0) std::swap(j,k);
        faces.push_back({i,j,k});
    }
    void tetra(std::array<unsigned,4> corners) {
        std::array<unsigned,4> inside{},outside{};
        unsigned a=0,b=0;
        for (auto v:corners) {
            if (grid.field[v]<0) inside[a++]=v;
            else outside[b++]=v;
        }
        if(a==0 || b==0) return;
        const Vec outward = grid.point(outside[0])-grid.point(inside[0]);
        if(a==1) {
            triangle(crossing(inside[0],outside[0]),crossing(inside[0],outside[1]),crossing(inside[0],outside[2]),outward);
        } else if(b==1) {
            triangle(crossing(inside[0],outside[0]),crossing(inside[1],outside[0]),crossing(inside[2],outside[0]),outward);
        } else {
            const unsigned p=crossing(inside[0],outside[0]), q=crossing(inside[0],outside[1]);
            const unsigned r=crossing(inside[1],outside[1]), s=crossing(inside[1],outside[0]);
            triangle(p,q,r,outward);
            triangle(p,r,s,outward);
        }
    }
    void size_to_mm() {
        Vec low=verts.at(0),high=low;
        for(const auto &p : verts) {
            low={std::min(low.x,p.x),std::min(low.y,p.y),std::min(low.z,p.z)};
            high={std::max(high.x,p.x),std::max(high.y,p.y),std::max(high.z,p.z)};
        }
        std::cout<<"Unscaled extents "<<high.x-low.x<<" "<<high.y-low.y<<" "<<high.z-low.z<<" mm\n";
        for(auto &p : verts) {
            p.x = (p.x-(low.x+high.x)*.5f)*43.0f/(high.x-low.x);
            p.y = (p.y-(low.y+high.y)*.5f)*32.0f/(high.y-low.y);
            p.z *= 45.0f/high.z;
        }
    }
    void stl(const std::string &filename) const {
        std::ofstream out(filename,std::ios::binary);
        if(!out) throw std::runtime_error("Could not open output.");
        const char header[80]="Speaking Stone | 1:6 | 43 x 32 x 45 mm | Z up, front -Y";
        out.write(header,80);
        const uint32_t count=uint32_t(faces.size());
        out.write(reinterpret_cast<const char*>(&count),4);
        const uint16_t attribute=0;
        for(const Face &face:faces) {
            const Vec a=verts[face[0]], b=verts[face[1]], c=verts[face[2]];
            const Vec n=cross(b-a,c-a);
            const float length=std::sqrt(dot(n,n));
            const Vec normal=length>0 ? n*(1/length) : Vec{0,0,0};
            for(Vec item:{normal,a,b,c}) {
                const float xyz[3]{item.x,item.y,item.z};
                out.write(reinterpret_cast<const char*>(xyz),12);
            }
            out.write(reinterpret_cast<const char*>(&attribute),2);
        }
        if(!out) throw std::runtime_error("Could not write entire model.");
    }
    int euler() const {
        return int(verts.size())-int(faces.size()/2);
    }
};

int main(int argc,char **argv) {
    if(argc<2) return 2;
    if (std::string(argv[1])=="--inspect") {
        for (const Vent &v : vents) {
            std::cout<<v.x<<","<<v.z<<": ";
            for(float y=-16; y<=1; y+=.5f) {
                const Vec p{v.x+.043f*(y+13.3f)*v.c,y,v.z-.062f*(y+13.3f)};
                const auto s=section_at(p.z);
                const float stone=stone_field(p,s);
                const float cavity=smooth_max(cavity_field(p),stone+1.95f,.30f);
                std::cout<<(stone>0 ? 'O' : cavity<0 ? 'C' : solid_field(p,s)<0 ? 'X' : '.');
            }
            std::cout<<"\n";
        }
        return 0;
    }
    if (std::string(argv[1])=="--topology") {
        float step=argc>2 ? std::stof(argv[2]) : .39f;
        const int first=argc>3 ? std::stoi(argv[3]) : -1;
        const int last=argc>4 ? std::stoi(argv[4]) : first;
        for(int i=first;i<=last;++i) {
            cavity_enabled = i!=-3;
            disabled_vents = i<-1 ? 8191u : i<0 ? 0u : 1u<<i;
            Grid grid(step);
            Mesh mesh(grid);
            std::cout<<i<<"  "<<mesh.euler()<<std::endl;
        }
        return 0;
    }
    const float pitch= argc>2 ? std::stof(argv[2]) : .17f;
    const Grid grid(pitch);
    Mesh mesh(grid);
    mesh.size_to_mm();
    mesh.stl(argv[1]);
    std::cout<<mesh.verts.size()<<" vertices, "<<mesh.faces.size()<<" triangles\n";
}
