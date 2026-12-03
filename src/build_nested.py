import argparse
from pathlib import Path

WORK=Path(__file__).resolve().parent
source=(WORK/"build_stone.cpp").read_text(encoding="utf-8")
prefix=source[:source.index("struct Grid {")]
mesh=source[source.index("using Face ="):source.index("int main(")]
mesh=mesh.replace('Speaking Stone | 1:6 | 43 x 32 x 45 mm | Z up, front -Y',
                  'Nested Speaking Stone | millimeter | Z up, front -Y')
new=r'''
struct Profile {
    static constexpr unsigned angles=360;
    static constexpr float dz=.16f;
    float a,b,apex,k=.78f, scale, height;
    unsigned levels;
    std::vector<float> radial;

    Profile(const std::string& input,float enlargement):scale(enlargement) {
        std::ifstream in(input,std::ios::binary);
        if(!in) throw std::runtime_error("Input STL not readable");
        in.seekg(80);
        uint32_t count=0; in.read(reinterpret_cast<char*>(&count),4);
        std::vector<Vec> points;
        points.reserve(count*3);
        float max_x=0,max_y=0,roof=0;
        for(unsigned i=0;i<count;++i) {
            float values[12]; uint16_t attr;
            in.read(reinterpret_cast<char*>(values),48);
            in.read(reinterpret_cast<char*>(&attr),2);
            for(int j=3;j<12;j+=3) {
                Vec p{values[j],values[j+1],values[j+2]};
                points.push_back(p);
                max_x=std::max(max_x,std::abs(p.x));
                max_y=std::max(max_y,std::abs(p.y));
                roof=std::max(roof,p.z+std::hypot(p.x,p.y)/k);
            }
        }
        if(!in) throw std::runtime_error("Incomplete input STL");
        float q=0;
        for(Vec p:points) q=std::max(q,std::sqrt(std::sqrt(four(p.x/max_x)+four(p.y/max_y))));
        a=max_x*q+1.15f;
        b=max_y*q+1.15f;
        apex=roof+1.5f;
        height=std::max(45.47f*scale,apex+4.4f);
        levels=unsigned(std::ceil(height/dz))+2;
        radial.resize(levels*angles);
        for(unsigned zi=0;zi<levels;++zi) {
            const float z=zi*dz;
            const Slice slice=section_at(z/scale);
            for(unsigned ai=0;ai<angles;++ai) {
                const float theta=ai*(6.283185307179586f/angles);
                const float c=std::cos(theta),s=std::sin(theta);
                float lo=0,hi=38;
                if(z/scale<45.47f) {
                    for(unsigned t=0;t<19;++t) {
                        const float r=(lo+hi)*.5f;
                        const float v=stone_field({r*c,r*s,z/scale},slice);
                        if(v<0) lo=r; else hi=r;
                    }
                }
                float inherited=lo*scale;
                const float mouth=1/std::sqrt(std::sqrt(four(c/(a+2.7f))+four(s/(b+2.7f))));
                const float guard=std::max(0.0f,std::min(mouth,k*(apex+3.7f-z)));
                // The last 1.6 mm closes as a compact smooth crown.
                const float crown=std::min(1.0f,std::max(0.0f,(height-z)/1.6f));
                const float px=guard*c,py=guard*s;
                const float rough=.70f+.87f*noise(px*.21f+3.1f,py*.21f-7.7f,z*.24f)
                    +.26f*noise(px*.67f-4.2f,py*.67f+8.5f,z*.73f);
                const float texture=std::clamp(rough,.10f,1.7f)*smooth(z/1.25f);
                const float textured_guard=guard+texture*smooth(guard/1.2f);
                float value=smooth_max(inherited,textured_guard,.70f)*crown;
                if(zi) value=std::min(value,radial[(zi-1)*angles+ai]+.55f*dz);
                radial[zi*angles+ai]=value;
            }
        }
        std::cout<<"cavity a "<<a<<" b "<<b<<" apex "<<apex<<" height "<<height<<"\n";
    }
    float radius(float theta,float z) const {
        if(z>=height) return 0;
        const float zi=std::max(0.0f,z)/dz;
        const unsigned zl=std::min(unsigned(zi),levels-2);
        const float at=theta*(angles/6.283185307179586f);
        const unsigned al=unsigned(at)%angles,ah=(al+1)%angles;
        return mix(mix(radial[zl*angles+al],radial[zl*angles+ah],at-std::floor(at)),
                   mix(radial[(zl+1)*angles+al],radial[(zl+1)*angles+ah],at-std::floor(at)),zi-zl);
    }
    float cavity(Vec p) const {
        const float mouth=(std::sqrt(std::sqrt(four(p.x/a)+four(p.y/b)))-1)*std::min(a,b);
        const float cone=(p.z+std::hypot(p.x,p.y)/k-apex)*(k/std::sqrt(1+k*k));
        return std::max(mouth,cone);
    }
    float field(Vec p) const {
        float theta=std::atan2(p.y,p.x);
        if(theta<0)theta+=6.283185307179586f;
        const float r=std::hypot(p.x,p.y);
        const float ext=std::max(r-radius(theta,p.z),p.z-height);
        float f=std::max(ext,-cavity(p));
        if(p.y<0) {
            const float stretch=scale;
            for(unsigned i=0;i<vents.size();++i) {
                const Vent& v=vents[i];
                const float xc=v.x*stretch,zc=(v.z+(i==0 ? .5f:0.0f))*stretch;
                const float w0=std::sqrt(sq(v.a*v.c)+sq(v.b*v.s));
                const float h0=std::sqrt(sq(v.a*v.s)+sq(v.b*v.c));
                const float w=.82f*std::clamp(w0,.98f,1.67f)*stretch;
                const float h=.85f*std::clamp(h0,1.04f,2.6f)*stretch;
                const float dx=p.x-xc,dz=p.z-zc;
                if(std::abs(dx)>w+.5f||dz>1.3f*w+.5f||dz<-h-.5f)continue;
                const float roof=(dz-1.30f*(w-std::abs(dx)))/std::sqrt(1+1.30f*1.30f);
                const float lower=dz<0 ? (std::sqrt(sq(dx/w)+sq(dz/h))-1)*std::min(w,h) : std::abs(dx)-w;
                const float hole=std::max({roof,lower,p.y});
                f=std::max(f,-hole);
            }
        }
        return std::max(f,-p.z);
    }
    void spec(const std::string& path) const {
        std::ofstream out(path);
        out<<"{\"center\":[0,0],\"mouth_axes\":["<<a<<","<<b<<"],\"mouth_exponent\":4,"
           <<"\"cone_slope\":"<<k<<",\"cone_apex\":"<<apex<<",\"height\":"<<height
           <<",\"outer_max_radial_expansion_per_z\":0.55,\"nominal_wall_mm\":2.3}";
    }
};

struct Grid {
    Vec low,high;
    float pitch;
    unsigned width,depth,height;
    std::vector<float> field;
    Grid(const Profile& shape,float step):pitch(step) {
        float extent=0;
        for(float r:shape.radial)extent=std::max(extent,r);
        low={-extent-1.037f,-extent-1.089f,-1.031f};
        high={extent+1.031f,extent+1.077f,shape.height+1.119f};
        width=unsigned(std::ceil((high.x-low.x)/step))+1;
        depth=unsigned(std::ceil((high.y-low.y)/step))+1;
        height=unsigned(std::ceil((high.z-low.z)/step))+1;
        field.resize(width*depth*height);
        for(unsigned k=0;k<height;++k) {
            const float z=low.z+k*pitch;
            for(unsigned j=0;j<depth;++j) {
                const float y=low.y+j*pitch;
                for(unsigned i=0;i<width;++i) {
                    const float v=shape.field({low.x+i*pitch,y,z});
                    field[id(i,j,k)]=std::abs(v)<.00024f ? std::copysign(.00024f,v):v;
                }
            }
        }
    }
    unsigned id(unsigned i,unsigned j,unsigned k)const {return (k*depth+j)*width+i;}
    Vec point(unsigned i)const {
        return {low.x+(i%width)*pitch,low.y+(i/width%depth)*pitch,low.z+(i/(width*depth))*pitch};
    }
};
'''
main=r'''
int main(int argc,char**argv) {
    if(argc!=6) {
        std::cerr<<"nested INPUT.stl OUTPUT.stl SCALE PITCH SPEC.json\n";return 2;
    }
    Profile shape(argv[1],std::stof(argv[3]));
    shape.spec(argv[5]);
    Grid grid(shape,std::stof(argv[4]));
    Mesh mesh(grid);
    mesh.stl(argv[2]);
    std::cout<<mesh.verts.size()<<" vertices, "<<mesh.faces.size()<<" faces, Euler "<<mesh.euler()<<"\n";
}
'''
if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Generate C++ source for a nesting stone shell.")
    parser.add_argument("output", type=Path, help="Path for the generated C++ file")
    args = parser.parse_args()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(prefix + new + mesh + main, encoding="utf-8")
