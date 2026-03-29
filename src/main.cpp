// BiodiversityBoids v4
// Type any location → GBIF finds what animals actually live there → simulate them
// Build: cmake --preset macos-arm64-vcpkg && cmake --build --preset build -j

#include <glad/glad.h>
#include <GLFW/glfw3.h>
#include <curl/curl.h>
#include <nlohmann/json.hpp>
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cctype>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <functional>
#include <future>
#include <iomanip>
#include <iostream>
#include <limits>
#include <optional>
#include <random>
#include <sstream>
#include <string>
#include <thread>
#include <unordered_map>
#include <vector>

using json = nlohmann::json;
namespace fs = std::filesystem;
static const float kPi = 3.14159265f;

// ============================================================
// Vec2 + math utils
// ============================================================
struct Vec2 {
    float x=0,y=0;
    Vec2()=default;
    Vec2(float x_,float y_):x(x_),y(y_){}
    Vec2 operator+(Vec2 o)  const{return Vec2(x+o.x,y+o.y);}
    Vec2 operator-(Vec2 o)  const{return Vec2(x-o.x,y-o.y);}
    Vec2 operator*(float s) const{return Vec2(x*s,y*s);}
    Vec2 operator/(float s) const{return Vec2(x/s,y/s);}
    Vec2& operator+=(Vec2 o){x+=o.x;y+=o.y;return*this;}
    Vec2& operator-=(Vec2 o){x-=o.x;y-=o.y;return*this;}
    Vec2& operator*=(float s){x*=s;y*=s;return*this;}
};
static float vd(Vec2 a,Vec2 b){return a.x*b.x+a.y*b.y;}
static float vl2(Vec2 v){return vd(v,v);}
static float vl(Vec2 v){return sqrtf(vl2(v));}
static Vec2  vn(Vec2 v){float l=vl(v);return l>1e-8f?v/l:Vec2(0,0);}
static Vec2  vc(Vec2 v,float m){return vl2(v)>m*m?vn(v)*m:v;}
static float fc(float v,float a,float b){return std::max(a,std::min(b,v));}
static float fl(float a,float b,float t){return a+(b-a)*t;}
static float hash01i(int x,int y){
    uint32_t h=2166136261u;
    h^=(uint32_t)(x*374761393);h*=16777619u;
    h^=(uint32_t)(y*668265263);h*=16777619u;
    h^=(h>>13);
    return (float)(h&0x00FFFFFFu)/16777215.0f;
}
static float uiScaleFromViewport(int sw,int sh){
    float sx=sw>0?(float)sw/1600.0f:1.0f;
    float sy=sh>0?(float)sh/900.0f:1.0f;
    return fc(std::min(sx,sy),0.85f,2.2f);
}
static float bandScore(float v,float goodLo,float goodHi,float softLo,float softHi){
    if(!std::isfinite(v))return 0.5f;
    if(goodLo>goodHi)std::swap(goodLo,goodHi);
    if(softLo>softHi)std::swap(softLo,softHi);
    if(v>=goodLo&&v<=goodHi)return 1.0f;
    if(v<=softLo||v>=softHi)return 0.0f;
    if(v<goodLo)return fc((v-softLo)/std::max(1e-6f,goodLo-softLo),0.0f,1.0f);
    return fc((softHi-v)/std::max(1e-6f,softHi-goodHi),0.0f,1.0f);
}
static float ratioClosenessScore(float observed,float target){
    observed=std::max(1e-5f,observed);
    target=std::max(1e-5f,target);
    float d=fabsf(logf(observed/target));
    return fc(expf(-d),0.0f,1.0f);
}
static std::string trimCopy(const std::string& s){
    size_t b=0,e=s.size();
    while(b<e&&std::isspace((unsigned char)s[b]))b++;
    while(e>b&&std::isspace((unsigned char)s[e-1]))e--;
    return s.substr(b,e-b);}
static std::string lowerCopy(std::string s){
    for(auto& c:s)c=(char)tolower((unsigned char)c);
    return s;
}
static std::string asciiClip(const std::string& s,size_t maxLen){
    std::string out;out.reserve(std::min(maxLen,s.size()));
    for(unsigned char ch:s){
        if(out.size()>=maxLen)break;
        if(ch>=32&&ch<=126)out.push_back((char)ch);
        else out.push_back('?');
    }
    return out;
}

static std::string canonSpeciesKey(std::string s){
    s=trimCopy(s);
    auto pos=s.find_first_of(",(");
    if(pos!=std::string::npos)s=s.substr(0,pos);
    while(!s.empty()&&s.back()==' ')s.pop_back();
    return lowerCopy(s);
}

static std::vector<std::string> parseCsvLine(const std::string& line){
    std::vector<std::string> out;
    std::string cur;
    bool inQ=false;
    for(size_t i=0;i<line.size();i++){
        char c=line[i];
        if(c=='"'){
            if(inQ&&i+1<line.size()&&line[i+1]=='"'){cur.push_back('"');i++;}
            else inQ=!inQ;
            continue;
        }
        if(c==','&&!inQ){out.push_back(trimCopy(cur));cur.clear();continue;}
        cur.push_back(c);
    }
    out.push_back(trimCopy(cur));
    if(!out.empty()&&out[0].size()>=3
       &&(unsigned char)out[0][0]==0xEF
       &&(unsigned char)out[0][1]==0xBB
       &&(unsigned char)out[0][2]==0xBF){
        out[0]=out[0].substr(3);
    }
    return out;
}

static std::optional<float> parseFloatField(const std::string& s){
    std::string t=trimCopy(s);
    if(t.empty())return std::nullopt;
    try{
        float v=std::stof(t);
        if(std::isfinite(v))return v;
    }catch(...){}
    return std::nullopt;
}

struct BBox  {double s=0,w=0,n=0,e=0;};
struct LatLon{double lat=0,lon=0;};
struct GeocodeCandidate{
    std::string displayName;
    std::string cls;
    std::string type;
    float importance=0.0f;
    LatLon ll;
    BBox bbox;
    bool hasBBox=false;
};

static void logI(const std::string& s){std::cerr<<"[info] "<<s<<"\n";}
static void logW(const std::string& s){std::cerr<<"[warn] "<<s<<"\n";}
static void logE(const std::string& s){std::cerr<<"[err]  "<<s<<"\n";}

// ============================================================
// HTTP
// ============================================================
static size_t writeCb(char* p,size_t sz,size_t n,void* ud){
    reinterpret_cast<std::string*>(ud)->append(p,sz*n);return sz*n;}

static const std::string kUA=
    "BiodiversityBoids/4.0 (educational; github.com/biodiversity-boids)";
static const char* kTerrainCacheVer="op8";

struct HttpR{long status=0;std::string body;};
struct NetworkPolicy{
    std::atomic<bool> allowNetwork{true};
    std::atomic<bool> offlineWarned{false};
};
static NetworkPolicy gNetworkPolicy;

static std::optional<HttpR> httpGet(const std::string& url,
    const std::vector<std::string>& hdrs={},long tmo=30){
    if(!gNetworkPolicy.allowNetwork.load(std::memory_order_relaxed)){
        bool wasWarned=gNetworkPolicy.offlineWarned.exchange(true,std::memory_order_relaxed);
        if(!wasWarned)logW("Network disabled (--offline). Using cache/local data only.");
        return std::nullopt;
    }
    CURL* c=curl_easy_init();if(!c)return std::nullopt;
    std::string body;
    curl_easy_setopt(c,CURLOPT_URL,url.c_str());
    curl_easy_setopt(c,CURLOPT_USERAGENT,kUA.c_str());
    curl_easy_setopt(c,CURLOPT_WRITEFUNCTION,writeCb);
    curl_easy_setopt(c,CURLOPT_WRITEDATA,&body);
    curl_easy_setopt(c,CURLOPT_FOLLOWLOCATION,1L);
    curl_easy_setopt(c,CURLOPT_TIMEOUT,tmo);
    struct curl_slist* hl=nullptr;
    for(auto& h:hdrs)hl=curl_slist_append(hl,h.c_str());
    if(hl)curl_easy_setopt(c,CURLOPT_HTTPHEADER,hl);
    CURLcode rc=curl_easy_perform(c);
    long st=0;curl_easy_getinfo(c,CURLINFO_RESPONSE_CODE,&st);
    if(hl)curl_slist_free_all(hl);
    curl_easy_cleanup(c);
    if(rc!=CURLE_OK){logW("curl: "+std::string(curl_easy_strerror(rc)));return std::nullopt;}
    return HttpR{st,body};}

// disk cache
static uint64_t fnv64(const std::string& s){
    uint64_t h=14695981039346656037ull;
    for(unsigned char c:s){h^=(uint64_t)c;h*=1099511628211ull;}return h;}
static std::string hex64(uint64_t v){
    std::ostringstream o;o<<std::hex<<std::setw(16)<<std::setfill('0')<<v;return o.str();}
static std::optional<std::string> diskGet(const std::string& dir,const std::string& key){
    auto p=fs::path(dir)/(key+".json");
    if(!fs::exists(p))return std::nullopt;
    std::ifstream in(p,std::ios::binary);std::ostringstream ss;ss<<in.rdbuf();return ss.str();}
static void diskPut(const std::string& dir,const std::string& key,const std::string& val){
    fs::create_directories(dir);
    std::ofstream(fs::path(dir)/(key+".json"),std::ios::binary)<<val;}
static std::optional<double> diskAgeHours(const std::string& dir,const std::string& key){
    auto p=fs::path(dir)/(key+".json");
    if(!fs::exists(p))return std::nullopt;
    std::error_code ec;
    auto wt=fs::last_write_time(p,ec);
    if(ec)return std::nullopt;
    auto now=fs::file_time_type::clock::now();
    auto age=now-wt;
    if(age<fs::file_time_type::duration::zero())age=fs::file_time_type::duration::zero();
    return std::chrono::duration_cast<std::chrono::minutes>(age).count()/60.0;
}

static std::string urlEnc(const std::string& s){
    std::ostringstream o;
    for(unsigned char c:s){
        if(isalnum(c)||c=='-'||c=='_'||c=='.'||c=='~')o<<c;
        else o<<'%'<<std::uppercase<<std::hex<<std::setw(2)<<std::setfill('0')<<(int)c
              <<std::nouppercase<<std::dec;}
    return o.str();}
static std::string wktPoly(const BBox& b){
    std::ostringstream o;
    o<<std::fixed<<std::setprecision(6)
     <<"POLYGON(("<<b.w<<" "<<b.s<<","<<b.e<<" "<<b.s<<","
     <<b.e<<" "<<b.n<<","<<b.w<<" "<<b.n<<","<<b.w<<" "<<b.s<<"))";
    return o.str();}
static std::string overpassBB(const BBox& b){
    std::ostringstream o;
    o<<std::fixed<<std::setprecision(6)<<b.s<<","<<b.w<<","<<b.n<<","<<b.e;
    return o.str();}

// ============================================================
// Geocode
// ============================================================
static std::vector<GeocodeCandidate> builtInGeocodeCandidates(const std::string& place,int limit){
    struct BuiltInPlace{
        const char* name;
        double lat;
        double lon;
        double halfDeg;
    };
    static const std::array<BuiltInPlace,8> kBuiltInPlaces{{
        {"Central Park, New York",40.7812,-73.9665,0.05},
        {"Yellowstone National Park",44.4280,-110.5885,0.18},
        {"Yosemite National Park",37.8651,-119.5383,0.15},
        {"Everglades National Park",25.2866,-80.8987,0.16},
        {"Serengeti National Park",-2.3333,34.8333,0.25},
        {"Kruger National Park",-23.9884,31.5547,0.22},
        {"Los Angeles, California",34.0522,-118.2437,0.14},
        {"London, United Kingdom",51.5072,-0.1276,0.10}
    }};
    std::string q=lowerCopy(trimCopy(place));
    if(q.empty())return {};
    std::vector<std::pair<float,GeocodeCandidate>> scored;
    for(const auto& p:kBuiltInPlaces){
        std::string n=lowerCopy(p.name);
        float score=0.0f;
        if(n==q)score=2.0f;
        else if(n.find(q)!=std::string::npos)score=1.2f;
        else if(q.find(n)!=std::string::npos)score=0.9f;
        if(score<=0.0f)continue;
        GeocodeCandidate c;
        c.displayName=p.name;
        c.cls="builtin";
        c.type="preset";
        c.importance=score;
        c.ll={p.lat,p.lon};
        c.bbox={c.ll.lat-p.halfDeg,c.ll.lon-p.halfDeg,c.ll.lat+p.halfDeg,c.ll.lon+p.halfDeg};
        c.hasBBox=true;
        scored.push_back({score,c});
    }
    std::sort(scored.begin(),scored.end(),[](const auto& a,const auto& b){return a.first>b.first;});
    std::vector<GeocodeCandidate> out;
    int n=std::min(limit,(int)scored.size());
    for(int i=0;i<n;i++)out.push_back(scored[(size_t)i].second);
    return out;
}

static std::vector<GeocodeCandidate> parseGeocodeCandidatesRaw(const std::string& raw,
    const std::string& place){
    std::vector<GeocodeCandidate> out;
    auto j=json::parse(raw,nullptr,false);
    if(j.is_discarded()||!j.is_array())return out;
    for(auto& o:j){
        if(!o.contains("lat")||!o.contains("lon"))continue;
        GeocodeCandidate c;
        if(o.contains("display_name")&&o["display_name"].is_string())
            c.displayName=o["display_name"].get<std::string>();
        if(c.displayName.empty())c.displayName=place;
        if(o.contains("class")&&o["class"].is_string())c.cls=o["class"].get<std::string>();
        if(o.contains("type")&&o["type"].is_string())c.type=o["type"].get<std::string>();
        if(o.contains("importance")&&o["importance"].is_number())
            c.importance=o["importance"].get<float>();
        try{
            c.ll.lat=std::stod(o["lat"].get<std::string>());
            c.ll.lon=std::stod(o["lon"].get<std::string>());
        }catch(...){continue;}
        if(o.contains("boundingbox")&&o["boundingbox"].is_array()&&o["boundingbox"].size()==4){
            try{
                c.bbox.s=std::stod(o["boundingbox"][0].get<std::string>());
                c.bbox.n=std::stod(o["boundingbox"][1].get<std::string>());
                c.bbox.w=std::stod(o["boundingbox"][2].get<std::string>());
                c.bbox.e=std::stod(o["boundingbox"][3].get<std::string>());
                c.hasBBox=true;
            }catch(...){}
        }
        out.push_back(std::move(c));
    }
    std::sort(out.begin(),out.end(),[](const GeocodeCandidate& a,const GeocodeCandidate& b){
        return a.importance>b.importance;
    });
    return out;
}

static std::vector<GeocodeCandidate> geocodeCandidates(const std::string& place,int limit=6){
    std::vector<GeocodeCandidate> out;
    if(trimCopy(place).empty())return out;
    limit=std::max(1,std::min(limit,12));
    std::string cacheDir="cache/geocode";
    std::string queryKey=lowerCopy(trimCopy(place));
    std::string key="gc2_"+hex64(fnv64(queryKey+"_"+std::to_string(limit)));
    auto raw=diskGet(cacheDir,key);
    if(raw){
        out=parseGeocodeCandidatesRaw(*raw,place);
        if(!out.empty())return out;
    }

    std::string url="https://nominatim.openstreetmap.org/search?format=jsonv2&addressdetails=1&accept-language=en"
                    "&limit="+std::to_string(limit)+"&q="+urlEnc(place);
    auto r=httpGet(url,{"Accept: application/json",
                        "Referer: https://github.com/biodiversity-boids"},15);
    if(r&&r->status==200){
        out=parseGeocodeCandidatesRaw(r->body,place);
        if(!out.empty())diskPut(cacheDir,key,r->body);
    }
    if(out.empty())out=builtInGeocodeCandidates(place,limit);
    return out;
}

static std::optional<LatLon> geocode(const std::string& place){
    auto cands=geocodeCandidates(place,1);
    if(cands.empty())return std::nullopt;
    return cands[0].ll;
}

static BBox bboxAround(LatLon c,double half){
    BBox b;b.s=c.lat-half;b.w=c.lon-half;b.n=c.lat+half;b.e=c.lon+half;return b;}

struct GeoProj{
    BBox bb;
    explicit GeoProj(const BBox& b):bb(b){}
    Vec2 toUV(LatLon p)const{
        float u=(float)((p.lon-bb.w)/(bb.e-bb.w));
        float v=(float)((p.lat-bb.s)/(bb.n-bb.s));
        return Vec2(u,v);}};

struct ElevationStats{
    bool ok=false;
    float meanM=0.0f;
    float reliefM=0.0f;
    float slope=0.0f; // rise/run proxy in [0,1]
};

struct WeatherStats{
    bool ok=false;
    float tempC=14.0f;
    float precipMm=0.0f;
    float windMs=2.5f;
};

struct EnvContext{
    ElevationStats elev;
    WeatherStats weather;
    float season=1.0f;
    float productivity=1.0f;
    float riverFrac=0.0f;
    float waterFrac=0.0f;
    float forestFrac=0.0f;
    float grassFrac=0.0f;
};

static double geoDistM(LatLon a,LatLon b){
    const double R=6371000.0;
    double p1=a.lat*kPi/180.0,p2=b.lat*kPi/180.0;
    double dp=(b.lat-a.lat)*kPi/180.0;
    double dl=(b.lon-a.lon)*kPi/180.0;
    double s=sin(dp*0.5),c=sin(dl*0.5);
    double h=s*s+cos(p1)*cos(p2)*c*c;
    return 2.0*R*asin(std::sqrt(std::max(0.0,std::min(1.0,h))));
}

static int localDayOfYear(){
    std::time_t t=std::time(nullptr);
    std::tm tm{};
#ifdef _WIN32
    localtime_s(&tm,&t);
#else
    localtime_r(&t,&tm);
#endif
    return tm.tm_yday+1;
}

static std::string weatherCacheKey(LatLon ll){
    std::ostringstream keyBuf;
    keyBuf<<"wx1_"<<std::fixed<<std::setprecision(2)<<ll.lat<<"_"<<ll.lon<<"_"<<localDayOfYear();
    return hex64(fnv64(keyBuf.str()));
}
static std::string weatherStableCacheKey(LatLon ll){
    std::ostringstream keyBuf;
    keyBuf<<"wxs1_"<<std::fixed<<std::setprecision(2)<<ll.lat<<"_"<<ll.lon;
    return hex64(fnv64(keyBuf.str()));
}

static float seasonalFactor(double latDeg){
    int doy=localDayOfYear();
    float s=0.5f+0.5f*sinf((float)((doy-80)*(2.0*kPi/365.0)));
    if(latDeg<0)s=1.0f-s;
    float amp=fc((float)std::abs(latDeg)/60.0f,0.0f,1.0f);
    return fl(1.0f-0.30f*amp,1.0f+0.30f*amp,s);
}

static ElevationStats fetchElevationStats(const BBox& bb){
    ElevationStats out;
    std::string cDir="cache/elev";
    std::string key="elev1_"+hex64(fnv64(overpassBB(bb)));
    std::optional<std::string> raw=diskGet(cDir,key);
    if(!raw){
        std::array<LatLon,9> pts{};
        int idx=0;
        for(int iy=0;iy<3;iy++)for(int ix=0;ix<3;ix++){
            double fy=(iy+0.5)/3.0,fx=(ix+0.5)/3.0;
            pts[idx++]={bb.s+(bb.n-bb.s)*fy,bb.w+(bb.e-bb.w)*fx};
        }
        std::ostringstream loc;
        for(size_t i=0;i<pts.size();i++){
            if(i)loc<<"|";
            loc<<std::fixed<<std::setprecision(6)<<pts[i].lat<<","<<pts[i].lon;
        }
        std::string url="https://api.opentopodata.org/v1/srtm90m?locations="+urlEnc(loc.str());
        auto r=httpGet(url,{"Accept: application/json"},20);
        if(r&&r->status==200&&r->body.find("\"results\"")!=std::string::npos){
            raw=r->body;
            diskPut(cDir,key,*raw);
        }
    }
    if(!raw)return out;
    auto j=json::parse(*raw,nullptr,false);
    if(j.is_discarded()||!j.contains("results")||!j["results"].is_array())return out;
    float mn=1e9f,mx=-1e9f,sum=0.0f;int n=0;
    for(const auto& r:j["results"]){
        if(!r.contains("elevation")||r["elevation"].is_null())continue;
        if(!r["elevation"].is_number())continue;
        float e=r["elevation"].get<float>();
        if(!std::isfinite(e))continue;
        mn=std::min(mn,e);mx=std::max(mx,e);sum+=e;n++;
    }
    if(n<=0)return out;
    LatLon sw{bb.s,bb.w},ne{bb.n,bb.e};
    double diag=std::max(1.0,geoDistM(sw,ne));
    out.ok=true;
    out.meanM=sum/n;
    out.reliefM=mx-mn;
    out.slope=fc(out.reliefM/(float)diag,0.0f,1.0f);
    return out;
}

static WeatherStats fetchWeatherStats(LatLon ll,bool forceRefresh=false,long netTimeout=15){
    WeatherStats out;
    std::string cDir="cache/weather";
    std::string keyDay=weatherCacheKey(ll);
    std::string keyStable=weatherStableCacheKey(ll);
    std::optional<std::string> raw=diskGet(cDir,keyDay);
    if(!raw)raw=diskGet(cDir,keyStable);
    if(!raw||forceRefresh){
        std::ostringstream url;
        url<<"https://api.open-meteo.com/v1/forecast?"
           <<"latitude="<<std::fixed<<std::setprecision(5)<<ll.lat
           <<"&longitude="<<std::fixed<<std::setprecision(5)<<ll.lon
           <<"&current=temperature_2m,precipitation,wind_speed_10m"
           <<"&forecast_days=1";
        auto r=httpGet(url.str(),{"Accept: application/json"},netTimeout);
        if(r&&r->status==200&&r->body.find("\"current\"")!=std::string::npos){
            raw=r->body;
            diskPut(cDir,keyDay,*raw);
            diskPut(cDir,keyStable,*raw);
        }
    }
    if(!raw)return out;
    auto j=json::parse(*raw,nullptr,false);
    if(j.is_discarded()||!j.contains("current"))return out;
    const auto& c=j["current"];
    if(c.contains("temperature_2m")&&c["temperature_2m"].is_number())
        out.tempC=c["temperature_2m"].get<float>();
    if(c.contains("precipitation")&&c["precipitation"].is_number())
        out.precipMm=c["precipitation"].get<float>();
    if(c.contains("wind_speed_10m")&&c["wind_speed_10m"].is_number())
        out.windMs=c["wind_speed_10m"].get<float>();
    out.ok=true;
    return out;
}

struct ElevationGrid{
    bool ok=false;
    int n=0;
    float minM=0.0f,maxM=0.0f;
    std::vector<float>h; // row-major, y=0 at north/top
};

static std::optional<ElevationGrid> fetchElevationGrid(const BBox& bb,int n=16,
    bool forceRefresh=false,long reqTimeout=25){
    n=std::max(8,std::min(n,48));
    std::string cDir="cache/elevgrid";
    std::string key="eg1_"+hex64(fnv64(overpassBB(bb)+"_"+std::to_string(n)));
    auto parseCached=[&](const std::string& raw)->std::optional<ElevationGrid>{
        auto j=json::parse(raw,nullptr,false);
        if(j.is_discarded()||!j.contains("n")||!j.contains("h"))return std::nullopt;
        if(!j["n"].is_number_integer()||!j["h"].is_array())return std::nullopt;
        int cn=j["n"].get<int>();
        if(cn<2||(int)j["h"].size()!=cn*cn)return std::nullopt;
        ElevationGrid eg;eg.ok=true;eg.n=cn;eg.h.resize((size_t)cn*cn);
        float mn=1e9f,mx=-1e9f;
        for(size_t i=0;i<eg.h.size();i++){
            if(!j["h"][i].is_number())return std::nullopt;
            eg.h[i]=j["h"][i].get<float>();
            mn=std::min(mn,eg.h[i]);mx=std::max(mx,eg.h[i]);
        }
        eg.minM=mn;eg.maxM=mx;
        return eg;
    };
    if(!forceRefresh){
        if(auto raw=diskGet(cDir,key)){
            if(auto cached=parseCached(*raw))return cached;
        }
    }

    std::vector<LatLon>pts((size_t)n*n);
    for(int y=0;y<n;y++)for(int x=0;x<n;x++){
        double fy=n>1?(double)y/(n-1):0.0;
        double fx=n>1?(double)x/(n-1):0.0;
        pts[(size_t)y*n+x]={bb.n-(bb.n-bb.s)*fy,bb.w+(bb.e-bb.w)*fx};
    }
    std::vector<float>h((size_t)n*n,std::numeric_limits<float>::quiet_NaN());
    const size_t kBatch=96;
    for(size_t off=0;off<pts.size();off+=kBatch){
        size_t cnt=std::min(kBatch,pts.size()-off);
        std::ostringstream loc;
        for(size_t i=0;i<cnt;i++){
            if(i)loc<<"|";
            auto& p=pts[off+i];
            loc<<std::fixed<<std::setprecision(6)<<p.lat<<","<<p.lon;
        }
        std::string url="https://api.opentopodata.org/v1/srtm90m?locations="+urlEnc(loc.str());
        auto r=httpGet(url,{"Accept: application/json"},reqTimeout);
        if(!r||r->status!=200)continue;
        auto j=json::parse(r->body,nullptr,false);
        if(j.is_discarded()||!j.contains("results")||!j["results"].is_array())continue;
        auto& arr=j["results"];
        for(size_t i=0;i<cnt&&i<arr.size();i++){
            if(!arr[i].contains("elevation")||arr[i]["elevation"].is_null())continue;
            if(!arr[i]["elevation"].is_number())continue;
            float e=arr[i]["elevation"].get<float>();
            if(std::isfinite(e))h[off+i]=e;
        }
    }
    float sum=0.0f,mn=1e9f,mx=-1e9f;int finiteN=0;
    for(float v:h){
        if(!std::isfinite(v))continue;
        sum+=v;mn=std::min(mn,v);mx=std::max(mx,v);finiteN++;
    }
    if(finiteN<(int)h.size()/3)return std::nullopt;
    float mean=finiteN>0?sum/finiteN:0.0f;
    for(int pass=0;pass<5;pass++){
        bool changed=false;
        std::vector<float>next=h;
        for(int y=0;y<n;y++)for(int x=0;x<n;x++){
            size_t idx=(size_t)y*n+x;
            if(std::isfinite(h[idx]))continue;
            float s=0.0f;int c=0;
            for(int dy=-1;dy<=1;dy++)for(int dx=-1;dx<=1;dx++){
                if(dx==0&&dy==0)continue;
                int nx=x+dx,ny=y+dy;
                if(nx<0||ny<0||nx>=n||ny>=n)continue;
                float nv=h[(size_t)ny*n+nx];
                if(std::isfinite(nv)){s+=nv;c++;}
            }
            if(c>0){next[idx]=s/c;changed=true;}
        }
        h.swap(next);
        if(!changed)break;
    }
    mn=1e9f;mx=-1e9f;
    for(float& v:h){
        if(!std::isfinite(v))v=mean;
        mn=std::min(mn,v);mx=std::max(mx,v);
    }

    ElevationGrid eg;eg.ok=true;eg.n=n;eg.h=std::move(h);eg.minM=mn;eg.maxM=mx;
    json out;
    out["n"]=eg.n;
    out["h"]=eg.h;
    diskPut(cDir,key,out.dump());
    return eg;
}

static ElevationStats elevationStatsFromGrid(const ElevationGrid& eg,const BBox& bb){
    ElevationStats out;
    if(!eg.ok||eg.n<2||eg.h.empty())return out;
    float mn=1e9f,mx=-1e9f,sum=0.0f;int n=0;
    for(float e:eg.h){
        if(!std::isfinite(e))continue;
        mn=std::min(mn,e);mx=std::max(mx,e);sum+=e;n++;
    }
    if(n<=0)return out;
    LatLon sw{bb.s,bb.w},ne{bb.n,bb.e};
    double diag=std::max(1.0,geoDistM(sw,ne));
    out.ok=true;
    out.meanM=sum/n;
    out.reliefM=mx-mn;
    out.slope=fc(out.reliefM/(float)diag,0.0f,1.0f);
    return out;
}

static std::vector<float> buildElevationContourVerts(const ElevationGrid& eg,int levelCount,float& stepMOut){
    std::vector<float>out;
    if(!eg.ok||eg.n<2)return out;
    float relief=eg.maxM-eg.minM;
    if(relief<8.0f)return out;
    levelCount=std::max(3,std::min(20,levelCount));
    float step=std::max(4.0f,relief/(float)(levelCount+1));
    stepMOut=step;
    auto at=[&](int x,int y){return eg.h[(size_t)y*eg.n+x];};
    auto pushV=[&](Vec2 p,std::array<float,4>col){
        out.push_back(fc(p.x,0.0f,1.0f));
        out.push_back(fc(p.y,0.0f,1.0f));
        out.push_back(col[0]);out.push_back(col[1]);out.push_back(col[2]);out.push_back(col[3]);
    };
    auto pushSeg=[&](Vec2 a,Vec2 b,float w,std::array<float,4>col){
        Vec2 d=b-a;float l=vl(d);
        if(l<1e-6f)return;
        Vec2 n=Vec2(-d.y/l,d.x/l)*(w*0.5f);
        Vec2 a0=a+n,a1=a-n,b0=b+n,b1=b-n;
        pushV(a0,col);pushV(a1,col);pushV(b0,col);
        pushV(b0,col);pushV(a1,col);pushV(b1,col);
    };
    auto contourTri=[&](Vec2 p0,float z0,Vec2 p1,float z1,Vec2 p2,float z2,
                        float iso,float w,std::array<float,4>col){
        std::array<Vec2,3>ips{};int n=0;
        auto edge=[&](Vec2 a,float za,Vec2 b,float zb){
            bool cross=(za<iso&&zb>=iso)||(za>=iso&&zb<iso);
            if(!cross)return;
            float den=zb-za;
            if(fabsf(den)<1e-9f)return;
            float t=fc((iso-za)/den,0.0f,1.0f);
            if(n<3)ips[n++]=a*(1.0f-t)+b*t;
        };
        edge(p0,z0,p1,z1);edge(p1,z1,p2,z2);edge(p2,z2,p0,z0);
        if(n==2)pushSeg(ips[0],ips[1],w,col);
        else if(n==3){
            float d01=vl2(ips[0]-ips[1]),d02=vl2(ips[0]-ips[2]),d12=vl2(ips[1]-ips[2]);
            if(d01>=d02&&d01>=d12)pushSeg(ips[0],ips[1],w,col);
            else if(d02>=d12)pushSeg(ips[0],ips[2],w,col);
            else pushSeg(ips[1],ips[2],w,col);
        }
    };
    for(int li=1;li<=levelCount;li++){
        float iso=eg.minM+step*(float)li;
        bool major=(li%5)==0;
        float w=major?0.0038f:0.0022f;
        std::array<float,4>col=major?std::array<float,4>{0.92f,0.90f,0.84f,0.50f}
                                     :std::array<float,4>{0.84f,0.82f,0.76f,0.34f};
        for(int y=0;y<eg.n-1;y++)for(int x=0;x<eg.n-1;x++){
            float z00=at(x,y),z10=at(x+1,y),z11=at(x+1,y+1),z01=at(x,y+1);
            float u0=(float)x/(float)(eg.n-1),u1=(float)(x+1)/(float)(eg.n-1);
            float v0=1.0f-(float)y/(float)(eg.n-1),v1=1.0f-(float)(y+1)/(float)(eg.n-1);
            Vec2 p00(u0,v0),p10(u1,v0),p11(u1,v1),p01(u0,v1);
            contourTri(p00,z00,p10,z10,p11,z11,iso,w,col);
            contourTri(p00,z00,p11,z11,p01,z01,iso,w,col);
        }
    }
    return out;
}

// ============================================================
// GBIF species discovery
// ============================================================

// Role in the ecosystem
enum class Role{Predator, Herbivore, Omnivore, Unknown};
enum class BodyType{Aerial, Mammal, Reptile, Other};
enum class ActivityPattern{Diurnal, Nocturnal, Cathemeral};
enum class BehaviourState{Forage, Rest, Transit, Hunt, Evade};
static int behaviourStateIndex(BehaviourState s){
    switch(s){
    case BehaviourState::Forage:  return 0;
    case BehaviourState::Rest:    return 1;
    case BehaviourState::Transit: return 2;
    case BehaviourState::Hunt:    return 3;
    case BehaviourState::Evade:   return 4;
    }
    return 0;
}

enum class SocialType{Solitary, Loose, Flock, Pack};
static constexpr uint8_t kPreyMammal = 1u<<0;
static constexpr uint8_t kPreyBird   = 1u<<1;
static constexpr uint8_t kPreyRept   = 1u<<2;
static constexpr uint8_t kPreyOther  = 1u<<3;

struct SpeciesInfo {
    std::string scientificName;
    std::string commonName;
    std::string className;    // e.g. Mammalia, Aves, Reptilia
    std::string order;
    Role        role       = Role::Unknown;
    BodyType    body       = BodyType::Other;
    int         sightings  = 0;   // count in this bbox
    float       r=1,g=1,b=1;     // display colour assigned later
    // Spawn + behaviour params derived from role/class
    float maxSpd=0.004f, maxF=0.0005f;
    float nR=0.04f, sR=0.012f, vis=0.10f;
    float prefWater=0, prefCover=0.6f, prefFood=0.6f, rdAv=0.5f;
    // Body-shape multipliers for more realistic movement variation.
    float cohW=1.0f, aliW=1.0f, sepW=1.0f;
    float homeW=1.0f, wanderW=1.0f, hazardW=1.0f, chaseW=1.0f;
    float staminaUse=1.0f, staminaRec=1.0f, glide=0.0f;
    // Trait and calibration fields.
    ActivityPattern activity=ActivityPattern::Diurnal;
    float bodyMassKg=1.0f;
    float targetKillsPerDay=0.0f;   // predators only
    float baseKillProb=0.15f;       // predators only
    float calibrPred=1.0f;          // online calibration multiplier
    float calibrHome=1.0f;          // online calibration multiplier
    float killIntervalSec=7200.0f;  // predators: preferred time between successful kills
    float feedIntervalSec=2400.0f;  // prey/omnivores: preferred time between feeding bouts
    float attackIntervalSec=120.0f; // predators: minimum interval between attack attempts
    float killBudgetPerDay=1.0f;    // predators: expected per-agent successful kills/day
    float chaseFatigueGain=1.0f;    // predators: fatigue accumulation while chasing
    float chaseFatigueRec=1.0f;     // predators: fatigue recovery when not chasing
    float basalMetabolism=1.0f;     // species metabolic scalar
    float maxTurnRate=2.2f;         // rad/s heading change cap (body + state tuned)
    float detectScale=1.0f;         // sensory effectiveness multiplier
    // iSSF-style step selection coefficients (logit space).
    float betaFood=1.1f;
    float betaCover=0.7f;
    float betaRisk=1.2f;
    float betaWater=0.7f;
    float betaRoad=0.5f;
    float betaPersist=0.6f;
    float slopeCost=1.0f;          // how strongly steep terrain reduces movement quality
    float humanAvoid=1.0f;         // sensitivity to urban/road disturbance
    float waterCross=0.35f;        // ability to cross water barriers (0=avoid, 1=can cross)
    float traitConfidence=0.55f;   // confidence in trait/data coverage for this species
    SocialType social=SocialType::Loose;
    float socialCoh=1.0f;
    float socialAli=1.0f;
    float socialSep=1.0f;
    float memoryW=0.7f;
    float maturityDays=260.0f;
    float lifespanDays=2400.0f;
    float fecundityPerDay=0.0006f;
    float mortalityPerDay=0.00045f;
    int carryingCap=0;
    // Predator diet envelope.
    uint8_t preyMask=0;
    float preyMinMassKg=0.0f;
    float preyMaxMassKg=0.0f;
};

struct SpeciesTrait{
    const char* sci;
    BodyType body;
    ActivityPattern activity;
    float massKg;
    float targetKillsPerDay;
    float baseKillProb;
    uint8_t preyMask;
    float preyMinMassKg;
    float preyMaxMassKg;
};

struct SpeciesTraitOverride{
    std::optional<BodyType> body;
    std::optional<ActivityPattern> activity;
    std::optional<float> massKg;
    std::optional<float> targetKillsPerDay;
    std::optional<float> baseKillProb;
    std::optional<float> attackIntervalSec;
    std::optional<float> killBudgetPerDay;
    std::optional<float> chaseFatigueGain;
    std::optional<float> chaseFatigueRec;
    std::optional<float> slopeCost;
    std::optional<float> humanAvoid;
    std::optional<float> waterCross;
    std::optional<uint8_t> preyMask;
    std::optional<float> preyMinMassKg;
    std::optional<float> preyMaxMassKg;
};

static std::unordered_map<std::string,SpeciesTraitOverride> gTraitOverrides;
static std::unordered_map<std::string,std::unordered_map<std::string,float>> gDietOverrides;
struct TerrainStats;
struct RealismBenchmarkProfile{
    std::string name="mixed";
    float detectGoodLo=0.18f;
    float detectGoodHi=0.60f;
    float detectSoftLo=0.03f;
    float detectSoftHi=0.90f;
    float killGoodLo=0.03f;
    float killGoodHi=0.22f;
    float killSoftLo=0.00f;
    float killSoftHi=0.40f;
    float predatorKpdRef=0.22f;
    float popDriftSoft=0.35f;
};
static std::unordered_map<std::string,RealismBenchmarkProfile> gRealismProfiles;

static RealismBenchmarkProfile makeProfile(std::string name,float dLo,float dHi,float dsLo,float dsHi,
    float kLo,float kHi,float ksLo,float ksHi,float kpd,float popDrift){
    RealismBenchmarkProfile p;
    p.name=std::move(name);
    p.detectGoodLo=dLo;p.detectGoodHi=dHi;p.detectSoftLo=dsLo;p.detectSoftHi=dsHi;
    p.killGoodLo=kLo;p.killGoodHi=kHi;p.killSoftLo=ksLo;p.killSoftHi=ksHi;
    p.predatorKpdRef=kpd;
    p.popDriftSoft=popDrift;
    return p;
}

static void setDefaultRealismProfiles(){
    gRealismProfiles.clear();
    gRealismProfiles["mixed"]=makeProfile("mixed",0.18f,0.60f,0.03f,0.90f,0.03f,0.22f,0.00f,0.40f,0.22f,0.35f);
    gRealismProfiles["urban"]=makeProfile("urban",0.10f,0.45f,0.02f,0.75f,0.01f,0.18f,0.00f,0.32f,0.14f,0.48f);
    gRealismProfiles["wetland"]=makeProfile("wetland",0.14f,0.56f,0.02f,0.84f,0.02f,0.20f,0.00f,0.34f,0.18f,0.40f);
    gRealismProfiles["wild"]=makeProfile("wild",0.20f,0.62f,0.04f,0.90f,0.03f,0.25f,0.00f,0.42f,0.28f,0.30f);
}

static void loadRealismBenchmarksCsv(const std::string& path){
    std::ifstream in(path);
    if(!in.good())return;
    std::string line;
    if(!std::getline(in,line))return;
    auto hdr=parseCsvLine(line);
    std::unordered_map<std::string,int> idx;
    for(int i=0;i<(int)hdr.size();i++)idx[lowerCopy(trimCopy(hdr[(size_t)i]))]=i;
    auto getCol=[&](const std::vector<std::string>& row,const std::string& name)->std::string{
        auto it=idx.find(name);
        if(it==idx.end())return "";
        int i=it->second;
        if(i<0||i>=(int)row.size())return "";
        return row[(size_t)i];
    };
    auto setF=[&](const std::string& col,float& dst){
        if(auto v=parseFloatField(col))dst=*v;
    };
    int rows=0;
    while(std::getline(in,line)){
        if(trimCopy(line).empty())continue;
        auto row=parseCsvLine(line);
        std::string key=lowerCopy(trimCopy(getCol(row,"profile")));
        if(key.empty())key=lowerCopy(trimCopy(getCol(row,"name")));
        if(key.empty())continue;
        auto it=gRealismProfiles.find(key);
        if(it==gRealismProfiles.end()){
            gRealismProfiles[key]=makeProfile(key,0.18f,0.60f,0.03f,0.90f,0.03f,0.22f,0.00f,0.40f,0.22f,0.35f);
            it=gRealismProfiles.find(key);
        }
        RealismBenchmarkProfile& p=it->second;
        setF(getCol(row,"detect_good_lo"),p.detectGoodLo);
        setF(getCol(row,"detect_good_hi"),p.detectGoodHi);
        setF(getCol(row,"detect_soft_lo"),p.detectSoftLo);
        setF(getCol(row,"detect_soft_hi"),p.detectSoftHi);
        setF(getCol(row,"kill_good_lo"),p.killGoodLo);
        setF(getCol(row,"kill_good_hi"),p.killGoodHi);
        setF(getCol(row,"kill_soft_lo"),p.killSoftLo);
        setF(getCol(row,"kill_soft_hi"),p.killSoftHi);
        setF(getCol(row,"predator_kpd_ref"),p.predatorKpdRef);
        setF(getCol(row,"pop_drift_soft"),p.popDriftSoft);
        p.popDriftSoft=std::max(0.08f,p.popDriftSoft);
        rows++;
    }
    if(rows>0)logI("Loaded realism benchmark profiles: "+std::to_string(rows));
}

static const RealismBenchmarkProfile& realismProfileForTerrain(const TerrainStats& t);

static std::optional<BodyType> parseBodyTypeToken(const std::string& v){
    std::string s=lowerCopy(trimCopy(v));
    if(s=="aerial"||s=="bird"||s=="aves")return BodyType::Aerial;
    if(s=="mammal"||s=="mammalia")return BodyType::Mammal;
    if(s=="reptile"||s=="reptilia"||s=="amphibia")return BodyType::Reptile;
    if(s=="other")return BodyType::Other;
    return std::nullopt;
}

static std::optional<ActivityPattern> parseActivityToken(const std::string& v){
    std::string s=lowerCopy(trimCopy(v));
    if(s=="diurnal"||s=="day")return ActivityPattern::Diurnal;
    if(s=="nocturnal"||s=="night")return ActivityPattern::Nocturnal;
    if(s=="cathemeral"||s=="mixed")return ActivityPattern::Cathemeral;
    return std::nullopt;
}

static std::optional<uint8_t> parsePreyMaskToken(const std::string& v){
    std::string s=lowerCopy(trimCopy(v));
    if(s.empty())return std::nullopt;
    uint8_t mask=0;
    std::string tok;
    auto flush=[&](){
        std::string t=lowerCopy(trimCopy(tok));
        tok.clear();
        if(t.empty())return;
        if(t=="mammal"||t=="mammalia")mask|=kPreyMammal;
        else if(t=="bird"||t=="aerial"||t=="aves")mask|=kPreyBird;
        else if(t=="reptile"||t=="reptilia"||t=="amphibia")mask|=kPreyRept;
        else if(t=="other")mask|=kPreyOther;
    };
    for(char c:s){
        if(c=='|'||c==';'||c=='+'||c=='/'){flush();continue;}
        tok.push_back(c);
    }
    flush();
    return mask;
}

static void loadTraitOverridesCsv(const std::string& path){
    std::ifstream in(path);
    if(!in.good())return;
    std::string line;
    if(!std::getline(in,line))return;
    auto hdr=parseCsvLine(line);
    std::unordered_map<std::string,int> idx;
    for(int i=0;i<(int)hdr.size();i++)idx[lowerCopy(trimCopy(hdr[(size_t)i]))]=i;
    auto getCol=[&](const std::vector<std::string>& row,const std::string& name)->std::string{
        auto it=idx.find(name);
        if(it==idx.end())return "";
        int i=it->second;
        if(i<0||i>=(int)row.size())return "";
        return row[(size_t)i];
    };
    int rows=0;
    while(std::getline(in,line)){
        if(trimCopy(line).empty())continue;
        auto row=parseCsvLine(line);
        std::string sci=getCol(row,"scientific_name");
        if(sci.empty())sci=getCol(row,"species");
        std::string key=canonSpeciesKey(sci);
        if(key.empty())continue;
        SpeciesTraitOverride ov;
        ov.body=parseBodyTypeToken(getCol(row,"body"));
        if(!ov.body)ov.body=parseBodyTypeToken(getCol(row,"body_type"));
        ov.activity=parseActivityToken(getCol(row,"activity"));
        if(!ov.activity)ov.activity=parseActivityToken(getCol(row,"activity_pattern"));
        ov.massKg=parseFloatField(getCol(row,"mass_kg"));
        if(!ov.massKg)ov.massKg=parseFloatField(getCol(row,"body_mass_kg"));
        ov.targetKillsPerDay=parseFloatField(getCol(row,"target_kills_per_day"));
        ov.baseKillProb=parseFloatField(getCol(row,"base_kill_prob"));
        ov.attackIntervalSec=parseFloatField(getCol(row,"attack_interval_sec"));
        ov.killBudgetPerDay=parseFloatField(getCol(row,"kill_budget_per_day"));
        ov.chaseFatigueGain=parseFloatField(getCol(row,"chase_fatigue_gain"));
        ov.chaseFatigueRec=parseFloatField(getCol(row,"chase_fatigue_rec"));
        ov.slopeCost=parseFloatField(getCol(row,"slope_cost"));
        ov.humanAvoid=parseFloatField(getCol(row,"human_avoid"));
        ov.waterCross=parseFloatField(getCol(row,"water_cross"));
        ov.preyMask=parsePreyMaskToken(getCol(row,"prey_mask"));
        ov.preyMinMassKg=parseFloatField(getCol(row,"prey_min_mass_kg"));
        ov.preyMaxMassKg=parseFloatField(getCol(row,"prey_max_mass_kg"));
        gTraitOverrides[key]=ov;
        rows++;
    }
    if(rows>0)logI("Loaded trait overrides: "+std::to_string(rows));
}

static void loadDietOverridesCsv(const std::string& path){
    std::ifstream in(path);
    if(!in.good())return;
    std::string line;
    if(!std::getline(in,line))return;
    auto hdr=parseCsvLine(line);
    std::unordered_map<std::string,int> idx;
    for(int i=0;i<(int)hdr.size();i++)idx[lowerCopy(trimCopy(hdr[(size_t)i]))]=i;
    auto getCol=[&](const std::vector<std::string>& row,const std::string& name)->std::string{
        auto it=idx.find(name);
        if(it==idx.end())return "";
        int i=it->second;
        if(i<0||i>=(int)row.size())return "";
        return row[(size_t)i];
    };
    int rows=0;
    while(std::getline(in,line)){
        if(trimCopy(line).empty())continue;
        auto row=parseCsvLine(line);
        std::string pred=getCol(row,"predator_scientific_name");
        if(pred.empty())pred=getCol(row,"predator");
        std::string prey=getCol(row,"prey_scientific_name");
        if(prey.empty())prey=getCol(row,"prey");
        std::string pk=canonSpeciesKey(pred),qk=canonSpeciesKey(prey);
        if(pk.empty()||qk.empty())continue;
        float w=1.0f;
        if(auto wf=parseFloatField(getCol(row,"weight")))w=*wf;
        w=fc(w,0.0f,2.0f);
        gDietOverrides[pk][qk]=w;
        rows++;
    }
    if(rows>0)logI("Loaded predator-prey overrides: "+std::to_string(rows));
}

static void loadExternalRealismOverrides(){
    gTraitOverrides.clear();
    gDietOverrides.clear();
    setDefaultRealismProfiles();
    loadTraitOverridesCsv("data/species_traits.csv");
    loadDietOverridesCsv("data/predator_prey.csv");
    loadRealismBenchmarksCsv("data/realism_benchmarks.csv");
}

static float dietOverrideWeight(const SpeciesInfo& pred,const SpeciesInfo& prey){
    auto it=gDietOverrides.find(canonSpeciesKey(pred.scientificName));
    if(it==gDietOverrides.end())return 1.0f;
    auto jt=it->second.find(canonSpeciesKey(prey.scientificName));
    if(jt==it->second.end())return 0.0f; // restrictive when predator is specified
    return fc(jt->second,0.0f,2.0f);
}

static const SpeciesTrait* findTrait(const std::string& scientificName);

static float traitCoverageScoreForSpecies(const SpeciesInfo& sp){
    std::string key=canonSpeciesKey(sp.scientificName);
    bool hasTrait=findTrait(sp.scientificName)!=nullptr;
    bool hasExt=gTraitOverrides.find(key)!=gTraitOverrides.end();
    bool hasDiet=false;
    if(sp.role==Role::Predator){
        auto it=gDietOverrides.find(key);
        hasDiet=it!=gDietOverrides.end()&&!it->second.empty();
    }
    float c=0.40f;
    if(hasTrait)c+=0.30f;
    if(hasExt)c+=0.24f;
    if(hasDiet)c+=0.10f;
    std::string cls=lowerCopy(sp.className);
    if(cls!="aves"&&cls!="mammalia"&&cls!="reptilia"&&cls!="amphibia")c-=0.06f;
    return fc(c,0.18f,0.98f);
}

static float speciesRuntimeConfidence(const SpeciesInfo& sp){
    float calPred=fabsf(logf(std::max(0.05f,sp.calibrPred)));
    float calHome=fabsf(logf(std::max(0.05f,sp.calibrHome)));
    float drift=fc((calPred+0.65f*calHome)/1.2f,0.0f,1.0f);
    return fc(sp.traitConfidence*fl(1.0f,0.72f,drift),0.12f,0.99f);
}

static const SpeciesTrait* findTrait(const std::string& scientificName){
    static const std::array<SpeciesTrait,18>kTraits={{
        {"Buteo jamaicensis",BodyType::Aerial,ActivityPattern::Diurnal,1.1f,0.8f,0.18f,(uint8_t)(kPreyMammal|kPreyBird),0.03f,1.10f},
        {"Accipiter cooperii",BodyType::Aerial,ActivityPattern::Diurnal,0.45f,1.1f,0.22f,kPreyBird,0.02f,0.35f},
        {"Falco peregrinus",BodyType::Aerial,ActivityPattern::Diurnal,0.9f,0.9f,0.20f,kPreyBird,0.02f,0.80f},
        {"Tyto alba",BodyType::Aerial,ActivityPattern::Nocturnal,0.5f,0.9f,0.18f,(uint8_t)(kPreyMammal|kPreyBird),0.015f,0.30f},
        {"Bubo virginianus",BodyType::Aerial,ActivityPattern::Nocturnal,1.4f,0.8f,0.18f,(uint8_t)(kPreyMammal|kPreyBird|kPreyRept),0.05f,2.50f},
        {"Canis latrans",BodyType::Mammal,ActivityPattern::Cathemeral,11.0f,0.35f,0.28f,(uint8_t)(kPreyMammal|kPreyBird|kPreyRept),0.05f,10.0f},
        {"Vulpes vulpes",BodyType::Mammal,ActivityPattern::Nocturnal,6.2f,0.25f,0.24f,(uint8_t)(kPreyMammal|kPreyBird|kPreyRept),0.03f,2.20f},
        {"Procyon lotor",BodyType::Mammal,ActivityPattern::Nocturnal,8.0f,0.10f,0.12f,(uint8_t)(kPreyMammal|kPreyRept),0.02f,0.40f},
        {"Didelphis virginiana",BodyType::Mammal,ActivityPattern::Nocturnal,2.5f,0.08f,0.10f,(uint8_t)(kPreyMammal|kPreyRept),0.01f,0.20f},
        {"Sciurus carolinensis",BodyType::Mammal,ActivityPattern::Diurnal,0.55f,0.0f,0.0f,0,0.0f,0.0f},
        {"Sylvilagus floridanus",BodyType::Mammal,ActivityPattern::Cathemeral,1.2f,0.0f,0.0f,0,0.0f,0.0f},
        {"Procyon",BodyType::Mammal,ActivityPattern::Nocturnal,7.0f,0.08f,0.12f,(uint8_t)(kPreyMammal|kPreyRept),0.02f,0.40f},
        {"Corvus brachyrhynchos",BodyType::Aerial,ActivityPattern::Diurnal,0.45f,0.0f,0.0f,0,0.0f,0.0f},
        {"Anas platyrhynchos",BodyType::Aerial,ActivityPattern::Diurnal,1.0f,0.0f,0.0f,0,0.0f,0.0f},
        {"Columba livia",BodyType::Aerial,ActivityPattern::Diurnal,0.35f,0.0f,0.0f,0,0.0f,0.0f},
        {"Thamnophis",BodyType::Reptile,ActivityPattern::Diurnal,0.2f,0.08f,0.12f,(uint8_t)(kPreyMammal|kPreyRept),0.005f,0.15f},
        {"Chelydra serpentina",BodyType::Reptile,ActivityPattern::Diurnal,8.0f,0.05f,0.10f,(uint8_t)(kPreyMammal|kPreyBird|kPreyRept),0.02f,1.20f},
        {"Chrysemys picta",BodyType::Reptile,ActivityPattern::Diurnal,0.4f,0.0f,0.0f,0,0.0f,0.0f}
    }};
    std::string needle=lowerCopy(scientificName);
    for(const auto& t:kTraits){
        std::string key=lowerCopy(t.sci);
        if(needle==key)return &t;
    }
    for(const auto& t:kTraits){
        std::string key=lowerCopy(t.sci);
        if(needle.find(key)!=std::string::npos||key.find(needle)!=std::string::npos)return &t;
    }
    return nullptr;
}

static float activityFactor(ActivityPattern p,float dayFrac){
    // dayFrac: [0,1), with 0 around midnight; peak daylight near 0.5.
    float daylight=0.5f+0.5f*sinf((dayFrac-0.25f)*2.0f*kPi);
    daylight=fc(daylight,0.0f,1.0f);
    switch(p){
    case ActivityPattern::Diurnal:   return fl(0.35f,1.0f,daylight);
    case ActivityPattern::Nocturnal: return fl(0.35f,1.0f,1.0f-daylight);
    case ActivityPattern::Cathemeral:return fl(0.75f,1.0f,0.5f+0.5f*fabsf(daylight-0.5f));
    }
    return 1.0f;
}

static uint8_t preyMaskForBody(BodyType b){
    switch(b){
    case BodyType::Mammal: return kPreyMammal;
    case BodyType::Aerial: return kPreyBird;
    case BodyType::Reptile:return kPreyRept;
    case BodyType::Other:  return kPreyOther;
    }
    return 0;
}

static bool canPredate(const SpeciesInfo& pred,const SpeciesInfo& prey){
    if(pred.role!=Role::Predator)return false;
    if(prey.role==Role::Predator)return false;
    if(pred.preyMask==0)return false;
    if((pred.preyMask&preyMaskForBody(prey.body))==0)return false;
    float m=std::max(0.005f,prey.bodyMassKg);
    if(m<pred.preyMinMassKg||m>pred.preyMaxMassKg)return false;
    if(!pred.scientificName.empty()&&pred.scientificName==prey.scientificName)return false;
    if(dietOverrideWeight(pred,prey)<=0.0f)return false;
    return true;
}

static float preyMassFit(const SpeciesInfo& pred,const SpeciesInfo& prey){
    float lo=std::max(0.005f,pred.preyMinMassKg);
    float hi=std::max(lo+0.01f,pred.preyMaxMassKg);
    float m=std::max(0.005f,prey.bodyMassKg);
    if(m<lo||m>hi)return 0.0f;
    float mid=sqrtf(lo*hi);
    float span=std::max(0.20f,logf(hi/lo));
    float z=fabsf(logf(m/mid))/span; // 0 near preferred mass, 1 near envelope edge
    return fc(1.0f-z*0.85f,0.22f,1.0f);
}

static float preyPreferenceWeight(const SpeciesInfo& pred,const SpeciesInfo& prey){
    float bodyPref=1.0f;
    if(pred.body==BodyType::Aerial){
        bodyPref=prey.body==BodyType::Mammal?1.15f:
                 prey.body==BodyType::Aerial?0.90f:
                 prey.body==BodyType::Reptile?0.70f:0.80f;
    }else if(pred.body==BodyType::Mammal){
        bodyPref=prey.body==BodyType::Mammal?1.08f:
                 prey.body==BodyType::Reptile?0.95f:
                 prey.body==BodyType::Aerial?0.72f:0.80f;
    }else if(pred.body==BodyType::Reptile){
        bodyPref=prey.body==BodyType::Reptile?1.05f:
                 prey.body==BodyType::Mammal?0.95f:0.70f;
    }

    std::string p=lowerCopy(pred.scientificName);
    std::string q=lowerCopy(prey.scientificName);
    float spPref=1.0f;
    if(p.find("buteo jamaicensis")!=std::string::npos){
        if(q.find("sciurus carolinensis")!=std::string::npos)spPref=1.28f;
        else if(q.find("sylvilagus floridanus")!=std::string::npos)spPref=1.16f;
        else if(q.find("corvus brachyrhynchos")!=std::string::npos)spPref=0.58f;
        else if(q.find("columba livia")!=std::string::npos)spPref=0.74f;
    }else if(p.find("accipiter cooperii")!=std::string::npos){
        if(prey.body==BodyType::Aerial)spPref=1.22f;
        else spPref=0.62f;
    }else if(p.find("procyon lotor")!=std::string::npos){
        if(q.find("sciurus carolinensis")!=std::string::npos)spPref=0.52f;
        else if(prey.body==BodyType::Mammal)spPref=0.88f;
        else spPref=0.70f;
    }else if(p.find("canis latrans")!=std::string::npos){
        if(q.find("sylvilagus floridanus")!=std::string::npos)spPref=1.24f;
    }
    float ov=dietOverrideWeight(pred,prey);
    return fc(bodyPref*spPref*fl(0.25f,1.4f,fc(ov/1.2f,0.0f,1.0f)),0.0f,1.7f);
}

// Classify by order — carnivore orders vs herbivore orders
static Role classifyOrder(const std::string& cls, const std::string& ord){
    // Lower everything
    std::string o=ord, c=cls;
    for(auto& ch:o) ch=(char)tolower(ch);
    for(auto& ch:c) ch=(char)tolower(ch);

    // Known predator orders
    static const std::vector<std::string> predOrders={
        "carnivora","falconiformes","accipitriformes","strigiformes",
        "crocodilia","squamata","scorpiones","araneae"};
    for(auto& po:predOrders) if(o==po)return Role::Predator;

    // Known herbivore orders
    static const std::vector<std::string> herbOrders={
        "artiodactyla","perissodactyla","lagomorpha","rodentia",
        "proboscidea","sirenia","diprotodontia","pilosa",
        "anseriformes","galliformes","passeriformes","columbiformes",
        "psittaciformes"};
    for(auto& ho:herbOrders) if(o==ho)return Role::Herbivore;

    // Omnivores
    static const std::vector<std::string> omniOrders={
        "primates","omnivora","chiroptera","insectivora","eulipotyphla"};
    for(auto& oo:omniOrders) if(o==oo)return Role::Omnivore;

    // Class-level fallback
    if(c=="aves") return Role::Omnivore;  // default birds to omnivore unless caught above
    if(c=="mammalia") return Role::Herbivore;

    return Role::Unknown;
}

// Look up GBIF species key + taxonomy for a scientific name
[[maybe_unused]] static bool enrichSpecies(SpeciesInfo& sp){
    std::string url="https://api.gbif.org/v1/species?name="+urlEnc(sp.scientificName)+"&limit=1";
    auto r=httpGet(url,{"Accept: application/json"},10);
    if(!r||r->status!=200)return false;
    auto j=json::parse(r->body,nullptr,false);
    if(j.is_discarded()||!j.contains("results")||j["results"].empty())return false;
    auto& res=j["results"][0];
    if(res.contains("class"))   sp.className=res["class"].get<std::string>();
    if(res.contains("order"))   sp.order=res["order"].get<std::string>();
    if(res.contains("vernacularName")) sp.commonName=res["vernacularName"].get<std::string>();
    sp.role=classifyOrder(sp.className,sp.order);
    return true;}

static std::optional<SpeciesInfo> fetchSpeciesByGbifKey(const std::string& key,int sightings){
    std::string cacheDir="cache/gbif_species";
    std::string cacheKey="sp1_"+hex64(fnv64(key));
    auto raw=diskGet(cacheDir,cacheKey);
    if(!raw){
        auto sr=httpGet("https://api.gbif.org/v1/species/"+key,{"Accept: application/json"},10);
        if(!sr||sr->status!=200)return std::nullopt;
        raw=sr->body;
        diskPut(cacheDir,cacheKey,*raw);
    }
    auto sj=json::parse(*raw,nullptr,false);
    if(sj.is_discarded()||!sj.contains("speciesKey"))return std::nullopt;

    SpeciesInfo sp;
    sp.sightings=sightings;
    if(sj.contains("scientificName"))sp.scientificName=sj["scientificName"].get<std::string>();
    // strip authorship — take up to first comma or first parenthesis
    {auto& sn=sp.scientificName;
     auto pos=sn.find_first_of(",(");
     if(pos!=std::string::npos)sn=sn.substr(0,pos);
     while(!sn.empty()&&sn.back()==' ')sn.pop_back();}
    if(sj.contains("vernacularName"))sp.commonName=sj["vernacularName"].get<std::string>();
    else if(sj.contains("canonicalName"))sp.commonName=sj["canonicalName"].get<std::string>();
    if(sj.contains("class"))sp.className=sj["class"].get<std::string>();
    if(sj.contains("order"))sp.order=sj["order"].get<std::string>();
    sp.role=classifyOrder(sp.className,sp.order);
    if(sp.role==Role::Unknown||sp.scientificName.empty())return std::nullopt;
    return sp;
}

static bool hasPredatorSpecies(const std::vector<SpeciesInfo>& species){
    for(const auto& sp:species)if(sp.role==Role::Predator)return true;
    return false;
}

static std::optional<SpeciesInfo> discoverPredatorCandidate(const BBox& bb,int facetLimit=220){
    std::ostringstream url;
    url<<"https://api.gbif.org/v1/occurrence/search?"
       <<"hasCoordinate=true&hasGeospatialIssue=false"
       <<"&basisOfRecord=HUMAN_OBSERVATION"
       <<"&kingdomKey=1"
       <<"&geometry="<<urlEnc(wktPoly(bb))
       <<"&limit=0&facet=speciesKey&facetLimit="<<facetLimit
       <<"&year=2018,2026";
    std::string cDir="cache/gbif_facets";
    std::string cKey="pred1_"+hex64(fnv64(overpassBB(bb)+"_"+std::to_string(facetLimit)));
    auto raw=diskGet(cDir,cKey);
    if(!raw){
        auto r=httpGet(url.str(),{"Accept: application/json"},25);
        if(!r||r->status!=200)return std::nullopt;
        raw=r->body;
        diskPut(cDir,cKey,*raw);
    }
    auto j=json::parse(*raw,nullptr,false);
    if(j.is_discarded()||!j.contains("facets"))return std::nullopt;

    std::vector<std::pair<int,std::string>> keyCounts;
    for(auto& fac:j["facets"]){
        if(!fac.contains("field")||fac["field"].get<std::string>()!="SPECIES_KEY")continue;
        for(auto& cnt:fac["counts"]){
            if(!cnt.contains("name")||!cnt.contains("count"))continue;
            keyCounts.push_back({cnt["count"].get<int>(),cnt["name"].get<std::string>()});
        }
        break;
    }
    std::sort(keyCounts.begin(),keyCounts.end(),[](auto& a,auto& b){return a.first>b.first;});
    int checked=0;
    std::optional<SpeciesInfo> aerialFallback;
    for(const auto& [count,key]:keyCounts){
        if(checked++>=facetLimit)break;
        auto sp=fetchSpeciesByGbifKey(key,count);
        if(!sp||sp->role!=Role::Predator)continue;
        std::string cls=lowerCopy(sp->className);
        if(cls!="aves")return sp;
        if(!aerialFallback)aerialFallback=sp;
    }
    return aerialFallback;
}

static void injectPredatorSpecies(std::vector<SpeciesInfo>& species,const SpeciesInfo& pred,int topN){
    if(hasPredatorSpecies(species))return;
    for(const auto& sp:species)if(sp.scientificName==pred.scientificName)return;
    if((int)species.size()<topN){species.push_back(pred);return;}
    int repl=-1;
    int weakest=std::numeric_limits<int>::max();
    for(int i=0;i<(int)species.size();i++){
        if(species[i].role==Role::Predator)continue;
        if(species[i].sightings<weakest){weakest=species[i].sightings;repl=i;}
    }
    if(repl>=0)species[repl]=pred;
}

enum class ClassBucket{Bird=0,Mammal=1,Reptile=2,Other=3};

static ClassBucket classBucketForSpecies(const SpeciesInfo& sp){
    std::string cls=lowerCopy(sp.className);
    if(cls=="aves")return ClassBucket::Bird;
    if(cls=="mammalia")return ClassBucket::Mammal;
    if(cls=="reptilia"||cls=="amphibia")return ClassBucket::Reptile;
    return ClassBucket::Other;
}

static float classDebiasWeight(ClassBucket b){
    switch(b){
    case ClassBucket::Bird:    return 0.72f; // downweight bird observer bias
    case ClassBucket::Mammal:  return 1.18f;
    case ClassBucket::Reptile: return 1.42f;
    case ClassBucket::Other:   return 1.05f;
    }
    return 1.0f;
}

static float discoveryRankScore(const SpeciesInfo& sp){
    ClassBucket b=classBucketForSpecies(sp);
    float obs=log1pf((float)std::max(0,sp.sightings)); // compress heavy-count tails
    float predBoost=sp.role==Role::Predator?1.05f:1.0f;
    float cov=traitCoverageScoreForSpecies(sp);
    return obs*classDebiasWeight(b)*predBoost*fl(0.74f,1.18f,cov);
}

// Query GBIF for top species in a bbox
// Returns species sorted by sighting count descending
static std::vector<SpeciesInfo> discoverSpecies(const BBox& bb, int topN=8){
    // Use GBIF occurrence facet to find most-observed species in bbox
    std::ostringstream url;
    url<<"https://api.gbif.org/v1/occurrence/search?"
       <<"hasCoordinate=true&hasGeospatialIssue=false"
       <<"&basisOfRecord=HUMAN_OBSERVATION"
       <<"&kingdomKey=1"   // Animalia only
       <<"&geometry="<<urlEnc(wktPoly(bb))
       <<"&limit=0&facet=speciesKey&facetLimit="<<(topN*10)  // get more, filter down
       <<"&year=2018,2026";
    std::string cDir="cache/gbif_facets";
    std::string cKey="facet2_"+hex64(fnv64(overpassBB(bb)+"_"+std::to_string(topN)));
    auto raw=diskGet(cDir,cKey);
    if(!raw){
        auto r=httpGet(url.str(),{"Accept: application/json"},25);
        if(!r||r->status!=200){logW("GBIF facet fail: "+std::to_string(r?r->status:0));return std::vector<SpeciesInfo>{};}
        raw=r->body;
        diskPut(cDir,cKey,*raw);
    }
    auto j=json::parse(*raw,nullptr,false);
    if(j.is_discarded()||!j.contains("facets"))return std::vector<SpeciesInfo>{};

    std::vector<std::pair<int,std::string>> keyCounts; // count, speciesKey
    for(auto& fac:j["facets"]){
        if(!fac.contains("field")||fac["field"].get<std::string>()!="SPECIES_KEY")continue;
        for(auto& cnt:fac["counts"]){
            if(!cnt.contains("name")||!cnt.contains("count"))continue;
            keyCounts.push_back({cnt["count"].get<int>(),cnt["name"].get<std::string>()});}
        break;}

    // Sort descending by count
    std::sort(keyCounts.begin(),keyCounts.end(),[](auto& a,auto& b){return a.first>b.first;});

    std::vector<SpeciesInfo> pool;
    int maxChecks=std::min((int)keyCounts.size(),std::max(topN*18,80));
    for(int i=0;i<maxChecks;i++){
        auto sp=fetchSpeciesByGbifKey(keyCounts[i].second,keyCounts[i].first);
        if(!sp)continue;
        bool dup=false;
        for(const auto& ex:pool)if(ex.scientificName==sp->scientificName){dup=true;break;}
        if(!dup)pool.push_back(*sp);
    }
    if(pool.empty())return std::vector<SpeciesInfo>{};
    std::vector<float> coverage(pool.size(),0.0f);
    for(size_t i=0;i<pool.size();i++)coverage[i]=traitCoverageScoreForSpecies(pool[i]);
    std::vector<float> score(pool.size(),0.0f);
    for(size_t i=0;i<pool.size();i++)score[i]=discoveryRankScore(pool[i]);
    std::vector<int> order(pool.size());
    for(int i=0;i<(int)order.size();i++)order[(size_t)i]=i;
    std::sort(order.begin(),order.end(),[&](int ia,int ib){
        float sa=score[(size_t)ia],sb=score[(size_t)ib];
        if(fabsf(sa-sb)>1e-6f)return sa>sb;
        return pool[(size_t)ia].sightings>pool[(size_t)ib].sightings;
    });

    std::vector<SpeciesInfo> picked;
    picked.reserve(topN);
    std::vector<uint8_t> used(pool.size(),0);
    std::array<int,4> byBucket{0,0,0,0};
    int birdCap=std::max(1,(int)std::ceil((float)topN*0.50f));
    const float minCov=0.46f;
    auto addIdx=[&](int idx){
        if(idx<0||idx>=(int)pool.size())return;
        if(used[(size_t)idx])return;
        used[(size_t)idx]=1;
        ClassBucket b=classBucketForSpecies(pool[(size_t)idx]);
        byBucket[(size_t)b]++;
        picked.push_back(pool[(size_t)idx]);
    };
    auto pickFromBucket=[&](ClassBucket want,bool enforceBirdCap,bool strictCov){
        for(int idx:order){
            if(used[(size_t)idx])continue;
            ClassBucket b=classBucketForSpecies(pool[(size_t)idx]);
            if(b!=want)continue;
            if(strictCov&&coverage[(size_t)idx]<minCov)continue;
            if(enforceBirdCap&&b==ClassBucket::Bird&&byBucket[(size_t)ClassBucket::Bird]>=birdCap)
                continue;
            addIdx(idx);
            return true;
        }
        return false;
    };

    // Seed non-avian representation first when available.
    const std::array<ClassBucket,3> seed={ClassBucket::Mammal,ClassBucket::Reptile,ClassBucket::Other};
    for(ClassBucket b:seed){
        if((int)picked.size()>=topN)break;
        (void)pickFromBucket(b,true,true);
    }

    // Fill by debiased global rank while capping bird dominance.
    for(int idx:order){
        if((int)picked.size()>=topN)break;
        if(used[(size_t)idx])continue;
        if(coverage[(size_t)idx]<minCov)continue;
        ClassBucket b=classBucketForSpecies(pool[(size_t)idx]);
        if(b==ClassBucket::Bird&&byBucket[(size_t)ClassBucket::Bird]>=birdCap)continue;
        addIdx(idx);
    }
    // Relax coverage threshold if we did not fill enough species.
    for(int idx:order){
        if((int)picked.size()>=topN)break;
        if(used[(size_t)idx])continue;
        ClassBucket b=classBucketForSpecies(pool[(size_t)idx]);
        if(b==ClassBucket::Bird&&byBucket[(size_t)ClassBucket::Bird]>=birdCap)continue;
        addIdx(idx);
    }
    // If cap blocked too hard (bird-only regions), fill remaining without cap.
    for(int idx:order){
        if((int)picked.size()>=topN)break;
        if(used[(size_t)idx])continue;
        addIdx(idx);
    }

    std::sort(picked.begin(),picked.end(),[](const SpeciesInfo& a,const SpeciesInfo& b){
        float sa=discoveryRankScore(a),sb=discoveryRankScore(b);
        if(fabsf(sa-sb)>1e-6f)return sa>sb;
        return a.sightings>b.sightings;
    });
    if((int)picked.size()>topN)picked.resize(topN);

    std::array<int,4>finalMix{0,0,0,0};
    float covMean=0.0f;
    for(auto& sp:picked){
        sp.traitConfidence=traitCoverageScoreForSpecies(sp);
        finalMix[(size_t)classBucketForSpecies(sp)]++;
        covMean+=sp.traitConfidence;
    }
    if(!picked.empty())covMean/=picked.size();
    logI("Species mix debiased -> birds "+std::to_string(finalMix[(size_t)ClassBucket::Bird])
        +", mammals "+std::to_string(finalMix[(size_t)ClassBucket::Mammal])
        +", reptiles/amphibians "+std::to_string(finalMix[(size_t)ClassBucket::Reptile])
        +", other "+std::to_string(finalMix[(size_t)ClassBucket::Other])
        +", trait confidence "+std::to_string((int)std::round(covMean*100.0f))+"%");
    return picked;}

// Assign simulation parameters from role + class
static void assignParams(SpeciesInfo& sp){
    std::string cls=lowerCopy(sp.className);
    std::string ord=lowerCopy(sp.order);
    bool isBird=(cls=="aves");
    bool isMammal=(cls=="mammalia");
    bool isReptile=(cls=="reptilia"||cls=="amphibia");
    sp.body=isBird?BodyType::Aerial:isMammal?BodyType::Mammal:isReptile?BodyType::Reptile:BodyType::Other;
    const SpeciesTraitOverride* extOv=nullptr;
    if(auto it=gTraitOverrides.find(canonSpeciesKey(sp.scientificName));it!=gTraitOverrides.end())
        extOv=&it->second;
    const SpeciesTrait* trait=findTrait(sp.scientificName);
    if(trait){
        sp.body=trait->body;
        sp.activity=trait->activity;
        sp.bodyMassKg=trait->massKg;
        sp.targetKillsPerDay=trait->targetKillsPerDay;
        sp.baseKillProb=trait->baseKillProb;
        sp.preyMask=trait->preyMask;
        sp.preyMinMassKg=trait->preyMinMassKg;
        sp.preyMaxMassKg=trait->preyMaxMassKg;
    }else{
        sp.activity=isBird?ActivityPattern::Diurnal:
                   isMammal?ActivityPattern::Cathemeral:
                   isReptile?ActivityPattern::Diurnal:ActivityPattern::Cathemeral;
        sp.bodyMassKg=isBird?0.5f:isMammal?3.0f:isReptile?1.2f:2.0f;
        sp.targetKillsPerDay=sp.role==Role::Predator?(sp.body==BodyType::Aerial?0.7f:0.25f):0.0f;
        sp.baseKillProb=sp.role==Role::Predator?(sp.body==BodyType::Aerial?0.16f:0.20f):0.0f;
        if(sp.role==Role::Predator){
            if(sp.body==BodyType::Aerial){
                sp.preyMask=(uint8_t)(kPreyMammal|kPreyBird);
                sp.preyMinMassKg=0.02f; sp.preyMaxMassKg=0.90f;
            }else if(sp.body==BodyType::Mammal){
                sp.preyMask=(uint8_t)(kPreyMammal|kPreyRept);
                sp.preyMinMassKg=0.02f; sp.preyMaxMassKg=1.40f;
            }else if(sp.body==BodyType::Reptile){
                sp.preyMask=(uint8_t)(kPreyMammal|kPreyRept);
                sp.preyMinMassKg=0.01f; sp.preyMaxMassKg=0.40f;
            }else{
                sp.preyMask=kPreyMammal;
                sp.preyMinMassKg=0.02f; sp.preyMaxMassKg=0.70f;
            }
        }else{
            sp.preyMask=0;
            sp.preyMinMassKg=0.0f; sp.preyMaxMassKg=0.0f;
        }
    }
    if(extOv){
        if(extOv->body)sp.body=*extOv->body;
        if(extOv->activity)sp.activity=*extOv->activity;
        if(extOv->massKg)sp.bodyMassKg=std::max(0.01f,*extOv->massKg);
        if(extOv->targetKillsPerDay)sp.targetKillsPerDay=std::max(0.0f,*extOv->targetKillsPerDay);
        if(extOv->baseKillProb)sp.baseKillProb=std::max(0.0f,*extOv->baseKillProb);
        if(extOv->preyMask)sp.preyMask=*extOv->preyMask;
        if(extOv->preyMinMassKg)sp.preyMinMassKg=std::max(0.0f,*extOv->preyMinMassKg);
        if(extOv->preyMaxMassKg)sp.preyMaxMassKg=std::max(0.0f,*extOv->preyMaxMassKg);
    }
    float mass=std::max(0.05f,sp.bodyMassKg);
    float massN=fc(log10f(mass+1.0f),0.0f,1.6f);

    // Baseline movement/energy multipliers.
    sp.cohW=1.0f; sp.aliW=1.0f; sp.sepW=1.0f;
    sp.homeW=1.0f; sp.wanderW=1.0f; sp.hazardW=1.0f; sp.chaseW=1.0f;
    sp.staminaUse=1.0f; sp.staminaRec=1.0f; sp.glide=0.0f;
    sp.calibrPred=1.0f; sp.calibrHome=1.0f;
    sp.maxTurnRate=2.2f; sp.detectScale=1.0f;
    sp.attackIntervalSec=120.0f;
    sp.killBudgetPerDay=std::max(0.10f,sp.targetKillsPerDay);
    sp.chaseFatigueGain=1.0f;
    sp.chaseFatigueRec=1.0f;
    sp.slopeCost=1.0f;
    sp.humanAvoid=1.0f;
    sp.waterCross=0.35f;
    sp.social=SocialType::Loose;
    sp.socialCoh=1.0f;
    sp.socialAli=1.0f;
    sp.socialSep=1.0f;
    sp.memoryW=0.7f;
    sp.maturityDays=260.0f;
    sp.lifespanDays=2400.0f;
    sp.fecundityPerDay=0.0006f;
    sp.mortalityPerDay=0.00045f;
    sp.carryingCap=0;

    switch(sp.role){
    case Role::Predator:
        sp.prefFood=0.3f; sp.prefCover=0.5f; sp.prefWater=0.2f; sp.rdAv=0.2f;
        sp.nR=0.055f; sp.sR=0.020f; sp.vis=0.18f;
        sp.betaFood=0.40f; sp.betaCover=0.32f; sp.betaRisk=0.40f;
        sp.betaWater=0.22f; sp.betaRoad=0.20f; sp.betaPersist=0.92f;
        sp.attackIntervalSec=95.0f;
        sp.killBudgetPerDay=std::max(0.20f,sp.targetKillsPerDay*1.22f);
        break;
    case Role::Herbivore:
        sp.prefFood=0.86f; sp.prefCover=0.75f; sp.prefWater=0.1f; sp.rdAv=0.65f;
        sp.nR=0.038f; sp.sR=0.013f; sp.vis=0.10f;
        sp.betaFood=1.35f; sp.betaCover=0.95f; sp.betaRisk=1.30f;
        sp.betaWater=0.72f; sp.betaRoad=0.78f; sp.betaPersist=0.58f;
        break;
    case Role::Omnivore:
        sp.prefFood=0.70f; sp.prefCover=0.60f; sp.prefWater=0.15f; sp.rdAv=0.45f;
        sp.nR=0.042f; sp.sR=0.015f; sp.vis=0.12f;
        sp.betaFood=1.05f; sp.betaCover=0.76f; sp.betaRisk=1.02f;
        sp.betaWater=0.58f; sp.betaRoad=0.56f; sp.betaPersist=0.66f;
        break;
    default:
        break;
    }

    if(sp.body==BodyType::Aerial){
        sp.maxSpd=(sp.role==Role::Predator?0.0145f:0.0080f)*powf(mass,-0.08f);
        sp.maxF=(sp.role==Role::Predator?0.00145f:0.00078f)*powf(mass,-0.15f);
        sp.glide=0.82f;
        sp.maxTurnRate=1.65f;
        sp.detectScale=1.22f;
        if(sp.role==Role::Predator){
            sp.attackIntervalSec*=0.85f;
            sp.chaseFatigueGain*=0.86f;
            sp.chaseFatigueRec*=1.18f;
        }
        sp.slopeCost*=0.24f;
        sp.humanAvoid*=0.34f;
        sp.waterCross=std::max(sp.waterCross,0.95f);
        sp.memoryW*=0.72f;
        sp.maturityDays*=0.72f;
        sp.lifespanDays*=0.78f;
        sp.fecundityPerDay*=1.12f;
        sp.social=sp.role==Role::Predator?SocialType::Solitary:SocialType::Flock;
        sp.staminaUse*=0.78f; sp.staminaRec*=1.22f;
        sp.cohW*=sp.role==Role::Predator?0.75f:1.10f;
        sp.aliW*=sp.role==Role::Predator?1.00f:1.34f;
        sp.sepW*=0.88f;
        sp.homeW*=0.52f; sp.wanderW*=0.80f;
        sp.hazardW*=0.56f; sp.chaseW*=sp.role==Role::Predator?1.32f:1.0f;
        sp.vis*=1.45f; sp.nR*=1.52f; sp.sR*=0.88f;
        sp.prefWater=std::max(sp.prefWater,0.45f);
        sp.rdAv*=0.28f;
        sp.betaPersist*=1.22f;
        sp.betaRoad*=0.65f;
        sp.betaWater*=0.85f;
        if(ord=="accipitriformes"||ord=="falconiformes"||ord=="strigiformes"){
            sp.cohW*=0.42f; sp.aliW*=0.74f; sp.chaseW*=1.18f;
            sp.homeW*=0.84f; sp.wanderW*=0.68f; sp.vis*=1.16f;
        }
    }else if(sp.body==BodyType::Mammal){
        sp.maxSpd=(sp.role==Role::Predator?0.010f:0.0063f)*powf(mass,-0.12f);
        sp.maxF=(sp.role==Role::Predator?0.00095f:0.00062f)*powf(mass,-0.22f);
        sp.glide=0.10f;
        sp.maxTurnRate=2.70f;
        sp.detectScale=1.0f;
        if(sp.role==Role::Predator){
            sp.attackIntervalSec*=1.18f;
            sp.chaseFatigueGain*=1.10f;
            sp.chaseFatigueRec*=0.95f;
        }
        sp.slopeCost*=1.05f;
        sp.humanAvoid*=sp.role==Role::Predator?0.72f:1.0f;
        sp.waterCross*=sp.role==Role::Predator?1.05f:0.82f;
        sp.memoryW*=1.10f;
        sp.maturityDays*=1.08f;
        sp.lifespanDays*=1.20f;
        sp.fecundityPerDay*=sp.role==Role::Predator?0.78f:1.0f;
        sp.social=sp.role==Role::Predator?SocialType::Solitary:SocialType::Loose;
        sp.staminaUse*=1.00f; sp.staminaRec*=1.00f;
        sp.cohW*=1.03f; sp.aliW*=0.95f; sp.sepW*=1.10f;
        sp.homeW*=1.05f; sp.wanderW*=0.95f;
        sp.hazardW*=1.02f; sp.chaseW*=sp.role==Role::Predator?1.12f:1.0f;
        sp.vis*=1.0f; sp.nR*=0.96f;
        sp.betaPersist*=0.96f;
        sp.betaRoad*=1.10f;
        if(ord=="carnivora"){sp.chaseW*=1.15f; sp.maxF*=1.08f;}
    }else if(sp.body==BodyType::Reptile){
        sp.maxSpd=(sp.role==Role::Predator?0.0060f:0.0040f)*powf(mass,-0.10f);
        sp.maxF=(sp.role==Role::Predator?0.00065f:0.00045f)*powf(mass,-0.18f);
        sp.glide=0.03f;
        sp.maxTurnRate=1.45f;
        sp.detectScale=0.86f;
        if(sp.role==Role::Predator){
            sp.attackIntervalSec*=1.28f;
            sp.chaseFatigueGain*=1.22f;
            sp.chaseFatigueRec*=0.82f;
        }
        sp.slopeCost*=1.22f;
        sp.humanAvoid*=1.06f;
        sp.waterCross*=1.28f;
        sp.memoryW*=1.20f;
        sp.maturityDays*=1.24f;
        sp.lifespanDays*=1.42f;
        sp.fecundityPerDay*=0.84f;
        sp.social=SocialType::Solitary;
        sp.staminaUse*=1.24f; sp.staminaRec*=0.76f;
        sp.cohW*=0.56f; sp.aliW*=0.62f; sp.sepW*=1.22f;
        sp.homeW*=1.25f; sp.wanderW*=0.70f;
        sp.hazardW*=1.20f; sp.chaseW*=sp.role==Role::Predator?1.12f:0.9f;
        sp.vis*=0.88f;
        sp.betaPersist*=1.20f;
        sp.betaRisk*=0.88f;
    }else{
        sp.maxSpd=(sp.role==Role::Predator?0.008f:0.005f)*powf(mass,-0.10f);
        sp.maxF=(sp.role==Role::Predator?0.0008f:0.00055f)*powf(mass,-0.18f);
        sp.glide=0.18f;
        sp.maxTurnRate=2.0f;
        sp.detectScale=0.94f;
        if(sp.role==Role::Predator){
            sp.attackIntervalSec*=1.08f;
            sp.chaseFatigueGain*=1.08f;
            sp.chaseFatigueRec*=0.92f;
        }
        sp.slopeCost*=0.96f;
        sp.humanAvoid*=0.86f;
        sp.waterCross*=0.92f;
        sp.memoryW*=0.95f;
        sp.social=sp.role==Role::Predator?SocialType::Solitary:SocialType::Loose;
        sp.staminaUse*=1.04f; sp.staminaRec*=0.95f;
        sp.betaPersist*=1.05f;
    }

    {
        std::string sci=lowerCopy(sp.scientificName);
        if(sci.find("procyon lotor")!=std::string::npos){
            sp.waterCross=std::max(sp.waterCross,0.62f);
            sp.humanAvoid*=0.60f;
        }else if(sci.find("anas ")!=std::string::npos||sci.find("branta ")!=std::string::npos){
            sp.waterCross=std::max(sp.waterCross,0.86f);
            sp.humanAvoid*=0.72f;
        }else if(sci.find("sciurus carolinensis")!=std::string::npos||
                 sci.find("sylvilagus floridanus")!=std::string::npos){
            sp.waterCross*=0.62f;
            sp.humanAvoid*=1.10f;
        }else if(sci.find("columba livia")!=std::string::npos||
                 sci.find("passer domesticus")!=std::string::npos||
                 sci.find("sturnus vulgaris")!=std::string::npos){
            sp.humanAvoid*=0.68f;
        }
        if(sci.find("canis latrans")!=std::string::npos||
           sci.find("canis lupus")!=std::string::npos||
           sci.find("lycaon pictus")!=std::string::npos){
            sp.social=SocialType::Pack;
        }
        if(sci.find("corvus")!=std::string::npos||
           sci.find("branta")!=std::string::npos||
           sci.find("anas ")!=std::string::npos){
            if(sp.role!=Role::Predator)sp.social=SocialType::Flock;
        }
    }

    switch(sp.social){
    case SocialType::Solitary:
        sp.socialCoh*=0.46f; sp.socialAli*=0.58f; sp.socialSep*=1.30f; sp.memoryW*=1.12f; break;
    case SocialType::Loose:
        sp.socialCoh*=0.92f; sp.socialAli*=0.94f; sp.socialSep*=1.05f; break;
    case SocialType::Flock:
        sp.socialCoh*=1.18f; sp.socialAli*=1.30f; sp.socialSep*=0.86f; sp.memoryW*=0.82f; break;
    case SocialType::Pack:
        sp.socialCoh*=1.10f; sp.socialAli*=1.14f; sp.socialSep*=0.94f; sp.memoryW*=1.02f; break;
    }

    if(extOv){
        if(extOv->attackIntervalSec)sp.attackIntervalSec=std::max(1.0f,*extOv->attackIntervalSec);
        if(extOv->killBudgetPerDay)sp.killBudgetPerDay=std::max(0.0f,*extOv->killBudgetPerDay);
        if(extOv->chaseFatigueGain)sp.chaseFatigueGain=std::max(0.0f,*extOv->chaseFatigueGain);
        if(extOv->chaseFatigueRec)sp.chaseFatigueRec=std::max(0.0f,*extOv->chaseFatigueRec);
        if(extOv->slopeCost)sp.slopeCost=std::max(0.0f,*extOv->slopeCost);
        if(extOv->humanAvoid)sp.humanAvoid=std::max(0.0f,*extOv->humanAvoid);
        if(extOv->waterCross)sp.waterCross=fc(*extOv->waterCross,0.0f,1.0f);
    }

    sp.maxSpd*=fl(1.0f,0.78f,massN*0.5f);
    sp.maxF*=fl(1.0f,0.80f,massN*0.5f);
    sp.maxSpd=fc(sp.maxSpd,0.0022f,0.018f);
    sp.maxF=fc(sp.maxF,0.00025f,0.0020f);
    sp.maxTurnRate=fc(sp.maxTurnRate,0.9f,3.6f);
    sp.detectScale=fc(sp.detectScale,0.55f,1.6f);
    sp.betaFood=fc(sp.betaFood,0.05f,2.4f);
    sp.betaCover=fc(sp.betaCover,0.02f,2.2f);
    sp.betaRisk=fc(sp.betaRisk,0.05f,2.6f);
    sp.betaWater=fc(sp.betaWater,0.00f,2.2f);
    sp.betaRoad=fc(sp.betaRoad,0.00f,2.2f);
    sp.betaPersist=fc(sp.betaPersist,0.05f,2.2f);
    sp.vis=fc(sp.vis,0.06f,0.28f);
    sp.nR=fc(sp.nR,0.022f,0.09f);
    sp.sR=fc(sp.sR,0.008f,0.03f);
    sp.attackIntervalSec=fc(sp.attackIntervalSec,35.0f,420.0f);
    sp.killBudgetPerDay=fc(sp.killBudgetPerDay,0.05f,6.0f);
    sp.chaseFatigueGain=fc(sp.chaseFatigueGain,0.40f,2.50f);
    sp.chaseFatigueRec=fc(sp.chaseFatigueRec,0.40f,2.60f);
    sp.slopeCost=fc(sp.slopeCost,0.05f,2.6f);
    sp.humanAvoid=fc(sp.humanAvoid,0.05f,2.4f);
    sp.waterCross=fc(sp.waterCross,0.0f,1.0f);
    sp.socialCoh=fc(sp.socialCoh,0.20f,1.8f);
    sp.socialAli=fc(sp.socialAli,0.20f,1.9f);
    sp.socialSep=fc(sp.socialSep,0.45f,1.8f);
    sp.memoryW=fc(sp.memoryW,0.20f,1.8f);
    sp.maturityDays=fc(sp.maturityDays,30.0f,2200.0f);
    sp.lifespanDays=fc(sp.lifespanDays,120.0f,9000.0f);
    sp.fecundityPerDay=fc(sp.fecundityPerDay,0.00005f,0.0045f);
    sp.mortalityPerDay=fc(sp.mortalityPerDay,0.00005f,0.0040f);
    if(sp.role!=Role::Predator){
        sp.preyMask=0;
        sp.preyMinMassKg=0.0f;
        sp.preyMaxMassKg=0.0f;
    }else{
        if(sp.preyMask==0)sp.preyMask=(uint8_t)(kPreyMammal|kPreyBird|kPreyRept);
        sp.preyMinMassKg=std::max(0.005f,sp.preyMinMassKg);
        sp.preyMaxMassKg=std::max(sp.preyMinMassKg+0.01f,sp.preyMaxMassKg);
    }

    // Feeding cadence and energetic baseline.
    if(sp.role==Role::Predator){
        float target=std::max(0.05f,sp.targetKillsPerDay);
        sp.killIntervalSec=fc(86400.0f/target,1200.0f,28800.0f);
        sp.attackIntervalSec=std::min(sp.attackIntervalSec,sp.killIntervalSec*0.30f);
        sp.killBudgetPerDay=fc(std::max(sp.killBudgetPerDay,target*1.15f),0.05f,6.0f);
        sp.feedIntervalSec=sp.killIntervalSec;
    }else{
        float massF=fc(log10f(sp.bodyMassKg+1.0f)/1.6f,0.0f,1.0f);
        float base=sp.role==Role::Herbivore?fl(1200.0f,4200.0f,massF)
                                            :fl(1800.0f,5400.0f,massF);
        sp.feedIntervalSec=fc(base,900.0f,7200.0f);
        sp.killIntervalSec=0.0f;
    }
    float massMeta=fl(0.72f,1.26f,fc(log10f(sp.bodyMassKg+1.0f)/1.5f,0.0f,1.0f));
    float bodyMeta=sp.body==BodyType::Aerial?1.10f:sp.body==BodyType::Reptile?0.78f:1.0f;
    sp.basalMetabolism=fc(massMeta*bodyMeta,0.55f,1.45f);
    sp.traitConfidence=traitCoverageScoreForSpecies(sp);
}

static void applyEnvToSpecies(std::vector<SpeciesInfo>& species,const EnvContext& env){
    float slopeN=env.elev.ok?fc(env.elev.slope/0.12f,0.0f,1.0f):0.0f;
    float reliefN=env.elev.ok?fc(env.elev.reliefM/1800.0f,0.0f,1.0f):0.0f;
    float windN=env.weather.ok?fc(env.weather.windMs/16.0f,0.0f,1.0f):0.0f;
    float dryness=env.weather.ok?fc(1.0f-env.weather.precipMm/4.0f,0.0f,1.0f):0.5f;
    float tempC=env.weather.ok?env.weather.tempC:14.0f;
    float riverWet=fc(env.riverFrac*2.0f+env.waterFrac,0.0f,1.0f);
    for(auto& sp:species){
        float prod=env.productivity;
        sp.prefFood=fc(sp.prefFood*fl(0.82f,1.24f,fc((prod-0.55f)/1.1f,0.0f,1.0f)),0.02f,1.0f);
        sp.prefWater=fc(sp.prefWater+0.18f*dryness+0.10f*riverWet,0.0f,1.0f);
        sp.staminaRec*=fl(0.88f,1.18f,fc((prod-0.55f)/1.1f,0.0f,1.0f));
        if(sp.body==BodyType::Mammal||sp.body==BodyType::Reptile){
            sp.maxSpd*=fl(1.0f,0.83f,slopeN);
            sp.maxF*=fl(1.0f,0.86f,slopeN);
            sp.homeW*=fl(1.0f,1.25f,reliefN);
        }
        if(sp.body==BodyType::Aerial){
            sp.maxF*=fl(1.0f,0.82f,windN);
            sp.vis*=fl(1.0f,0.90f,windN);
        }
        if(sp.body==BodyType::Reptile){
            float t=fc((tempC-4.0f)/24.0f,0.35f,1.20f);
            sp.maxSpd*=t;
            sp.staminaRec*=fl(0.55f,1.10f,t);
        }
        if(sp.role==Role::Predator){
            sp.targetKillsPerDay*=fl(1.12f,0.82f,fc((prod-0.55f)/1.1f,0.0f,1.0f));
            sp.baseKillProb*=fl(1.06f,0.90f,fc((prod-0.55f)/1.1f,0.0f,1.0f));
        }
        sp.maxSpd=fc(sp.maxSpd,0.0018f,0.020f);
        sp.maxF=fc(sp.maxF,0.00020f,0.0022f);
        sp.prefFood=fc(sp.prefFood,0.02f,1.0f);
        sp.prefCover=fc(sp.prefCover,0.0f,1.0f);
        sp.prefWater=fc(sp.prefWater,0.0f,1.0f);
        sp.vis=fc(sp.vis,0.05f,0.32f);
        sp.staminaRec=fc(sp.staminaRec,0.35f,1.8f);
        sp.targetKillsPerDay=fc(sp.targetKillsPerDay,0.02f,2.0f);
        sp.baseKillProb=fc(sp.baseKillProb,0.02f,0.38f);
    }
}

// Assign distinct colours to species list
// Predators = red/orange palette, Herbivores = green/cyan, Omnivores = yellow/purple
static void assignColours(std::vector<SpeciesInfo>& species){
    // Palettes per role
    static const float predCols[][3]={
        {1.0f,0.15f,0.05f},{1.0f,0.50f,0.05f},{0.9f,0.10f,0.40f},{1.0f,0.70f,0.10f}};
    static const float herbCols[][3]={
        {0.15f,0.95f,0.25f},{0.05f,0.85f,0.65f},{0.60f,0.95f,0.10f},
        {0.10f,0.70f,0.90f},{0.50f,0.90f,0.30f}};
    static const float omniCols[][3]={
        {0.95f,0.90f,0.10f},{0.80f,0.40f,0.90f},{0.90f,0.70f,0.30f},{0.60f,0.80f,0.95f}};
    int pi=0,hi=0,oi=0;
    for(auto& sp:species){
        switch(sp.role){
        case Role::Predator:
            {auto& c=predCols[pi++%4];sp.r=c[0];sp.g=c[1];sp.b=c[2];}break;
        case Role::Herbivore:
            {auto& c=herbCols[hi++%5];sp.r=c[0];sp.g=c[1];sp.b=c[2];}break;
        case Role::Omnivore:
            {auto& c=omniCols[oi++%4];sp.r=c[0];sp.g=c[1];sp.b=c[2];}break;
        default:sp.r=sp.g=sp.b=0.7f;break;}}}

// ============================================================
// Terrain
// ============================================================
enum class TK:uint8_t{Unk=0,Water=1,Wet=2,Forest=3,Grass=4,Farm=5,Park=6,Urban=7,Road=8,River=9};
static uint16_t tkB(TK k){return(uint16_t)(1u<<(uint8_t)k);}
static constexpr int kTkSlots=16;
struct Cell{
    uint16_t mask=0;
    float speed=1,cover=0.05f,risk=0.3f,food=0.2f,water=0;
    float human=0.0f; // road/urban disturbance intensity
    float slope=0.0f; // terrain steepness proxy [0,1]
};

static TK classifyTags(const json& t){
    auto has=[&](const std::string& k,const std::string& v){
        return t.contains(k)&&t[k].is_string()&&t[k].get<std::string>()==v;};
    auto hasAny=[&](const std::string& k,const std::vector<std::string>& vals){
        if(!t.contains(k)||!t[k].is_string())return false;
        std::string tv=t[k].get<std::string>();
        for(const auto& v:vals)if(tv==v)return true;
        return false;
    };
    auto hasK=[&](const std::string& k){return t.contains(k);};
    if(has("natural","water")||has("water","lake")||has("water","reservoir")||
       has("water","pond")||has("waterway","riverbank")||has("landuse","reservoir"))
        return TK::Water;
    if(has("natural","wetland"))return TK::Wet;
    if(has("landuse","forest")||has("natural","wood"))return TK::Forest;
    if(hasAny("natural",{"grassland","scrub","heath","fell","shrubland"})||
       hasAny("landuse",{"meadow","grass","recreation_ground","village_green","allotments"})||
       hasAny("leisure",{"pitch","golf_course"}))return TK::Grass;
    if(hasAny("landuse",{"farmland","orchard","vineyard","plant_nursery"}))return TK::Farm;
    if(has("leisure","park")||has("leisure","nature_reserve")||
       has("leisure","garden")||
       has("boundary","national_park")||has("boundary","protected_area"))return TK::Park;
    if(hasAny("waterway",{"river","canal","stream"}))return TK::River;
    if(hasK("building")||hasK("building:part"))return TK::Urban;
    if(hasAny("landuse",{"residential","commercial","industrial","retail","construction","garages"}))
        return TK::Urban;
    if(hasK("highway"))return TK::Road;
    return TK::Unk;}

struct OPoly{TK k;std::vector<Vec2>pts;};
struct OLine{TK k;std::vector<Vec2>pts;float thick=0.002f;};

class Grid{
public:
    int w_,h_;
    Grid(int w,int h):w_(w),h_(h),c_(w*h){}
    Cell& at(int x,int y){return c_[y*w_+x];}
    const Cell& at(int x,int y)const{return c_[y*w_+x];}
    Cell sample(Vec2 p)const{
        int x=std::max(0,std::min(w_-1,(int)(p.x*w_)));
        int y=std::max(0,std::min(h_-1,(int)(p.y*h_)));
        return at(x,y);}
    void applyPolys(const std::vector<OPoly>& polys){
        for(auto& poly:polys){
            if(poly.pts.size()<4)continue;
            float x0=1,y0=1,x1=0,y1=0;
            for(auto& p:poly.pts){x0=std::min(x0,p.x);y0=std::min(y0,p.y);
                                   x1=std::max(x1,p.x);y1=std::max(y1,p.y);}
            int ix0=gi(x0*w_),iy0=gi(y0*h_),ix1=gi(x1*w_),iy1=gi(y1*h_);
            for(int y=iy0;y<=iy1;y++)for(int x=ix0;x<=ix1;x++){
                Vec2 cp((x+.5f)/w_,(y+.5f)/h_);
                if(pip(poly.pts,cp))at(x,y).mask|=tkB(poly.k);}}}
    void applyLines(const std::vector<OLine>& lines){
        for(auto& ln:lines)
            for(size_t i=1;i<ln.pts.size();i++){
                Vec2 a=ln.pts[i-1],b=ln.pts[i];
                int steps=std::max(1,(int)ceil(vl(b-a)*std::max(w_,h_)*2));
                for(int s=0;s<=steps;s++){
                    float t=steps?(float)s/steps:0;
                    Vec2 p=a*(1-t)+b*t;
                    if(p.x<0.0f||p.x>1.0f||p.y<0.0f||p.y>1.0f)continue;
                    int cx=(int)std::floor(p.x*w_),cy=(int)std::floor(p.y*h_);
                    if(cx<0||cy<0||cx>=w_||cy>=h_)continue;
                    int r=ln.k==TK::River
                         ?std::max(0,(int)std::round(ln.thick*std::max(w_,h_)*0.45f))
                         :std::max(1,(int)(ln.thick*std::max(w_,h_)));
                    for(int dy=-r;dy<=r;dy++)for(int dx=-r;dx<=r;dx++){
                        int ix=cx+dx,iy=cy+dy;
                        if(ix>=0&&iy>=0&&ix<w_&&iy<h_)at(ix,iy).mask|=tkB(ln.k);}}}}
    void bake(){
        // Propagate known habitat into sparse OSM areas so wilderness does not render as "void".
        std::array<int,kTkSlots> clsCount{}; // indexed by TK value
        for(int i=0;i<4;i++){
            std::vector<uint16_t> next(c_.size(),0);
            for(int y=0;y<h_;y++)for(int x=0;x<w_;x++){
                const Cell& cur=at(x,y);
                if(cur.mask!=0)continue;
                std::array<int,kTkSlots> nb{};
                for(int dy=-1;dy<=1;dy++)for(int dx=-1;dx<=1;dx++){
                    if(dx==0&&dy==0)continue;
                    int nx=x+dx,ny=y+dy;
                    if(nx<0||ny<0||nx>=w_||ny>=h_)continue;
                    uint16_t m=at(nx,ny).mask;
                    for(TK k:{TK::Forest,TK::Grass,TK::Park,TK::Wet,TK::Farm,TK::Urban,TK::Water}){
                        if(m&tkB(k))nb[(int)k]++;
                    }
                }
                TK best=TK::Unk;int bestN=0;
                for(TK k:{TK::Forest,TK::Grass,TK::Park,TK::Wet,TK::Farm,TK::Urban,TK::Water}){
                    int n=nb[(int)k];
                    if(n>bestN){bestN=n;best=k;}
                }
                if(bestN>=3)next[(size_t)(y*w_+x)]=tkB(best);
            }
            bool changed=false;
            for(size_t idx=0;idx<c_.size();idx++){
                if(next[idx]!=0){c_[idx].mask|=next[idx];changed=true;}
            }
            if(!changed)break;
        }
        for(const auto& c:c_){
            for(TK k:{TK::Forest,TK::Grass,TK::Park,TK::Wet,TK::Farm,TK::Urban,TK::Water}){
                if(c.mask&tkB(k))clsCount[(int)k]++;
            }
        }
        TK dominant=TK::Grass;int domN=0;
        for(TK k:{TK::Forest,TK::Grass,TK::Park,TK::Wet,TK::Farm}){
            int n=clsCount[(int)k];
            if(n>domN){domN=n;dominant=k;}
        }
        if(domN==0)dominant=TK::Grass;
        for(auto& c:c_){
            if(c.mask==0)c.mask|=tkB(dominant);
        }

        for(auto& c:c_){
            bool W=(c.mask&tkB(TK::Water))!=0,Wt=(c.mask&tkB(TK::Wet))!=0;
            bool F=(c.mask&tkB(TK::Forest))!=0,G=(c.mask&tkB(TK::Grass))!=0;
            bool Fm=(c.mask&tkB(TK::Farm))!=0,P=(c.mask&tkB(TK::Park))!=0;
            bool U=(c.mask&tkB(TK::Urban))!=0,R=(c.mask&tkB(TK::Road))!=0;
            bool Rv=(c.mask&tkB(TK::River))!=0;
            c.human=0.05f;
            c.slope=0.0f;
            if(W){c.speed=0.3f;c.cover=0;c.risk=0.1f;c.food=0;c.water=1;c.human=0.02f;continue;}
            c.water=Wt?0.4f:0;
            if(F)      {c.speed=0.80f;c.cover=0.95f;c.food=0.35f;c.risk=0.12f;}
            else if(G) {c.speed=1.05f;c.cover=0.15f;c.food=0.95f;c.risk=0.38f;}
            else if(Fm){c.speed=1.10f;c.cover=0.08f;c.food=0.80f;c.risk=0.55f;}
            else if(P) {c.speed=1.05f;c.cover=0.28f;c.food=0.65f;c.risk=0.42f;}
            else if(U) {c.speed=0.95f;c.cover=0.22f;c.food=0.25f;c.risk=0.72f;}
            if(F)c.human=0.10f;
            else if(G)c.human=0.16f;
            else if(P)c.human=0.26f;
            else if(Fm)c.human=0.34f;
            else if(U)c.human=0.78f;
            else if(Wt)c.human=0.14f;
            if(Rv){
                bool urbanish=U||R;
                c.water=std::max(c.water,urbanish?0.34f:0.62f);
                c.cover=std::max(c.cover,urbanish?0.18f:0.22f);
                c.food=std::max(c.food,urbanish?0.30f:0.45f);
                c.speed*=urbanish?0.92f:0.78f;
                c.risk=std::min(c.risk,urbanish?0.48f:0.28f);
                c.human=std::max(c.human,urbanish?0.26f:0.08f);
            }
            if(Wt){c.speed*=0.88f;c.cover=std::max(c.cover,0.38f);c.food=std::max(c.food,0.5f);}
            if(R){
                c.risk=std::min(1.f,c.risk+0.38f);
                c.speed*=1.05f;
                c.human=std::max(c.human,0.88f);
            }
            c.human=fc(c.human,0.0f,1.0f);
        }}
private:
    static bool pip(const std::vector<Vec2>& poly,Vec2 p){
        bool in=false;
        for(size_t i=0,j=poly.size()-1;i<poly.size();j=i++){
            const Vec2& a=poly[i];const Vec2& b=poly[j];
            if(((a.y>p.y)!=(b.y>p.y))&&
               (p.x<(b.x-a.x)*(p.y-a.y)/((b.y-a.y)+1e-12f)+a.x))in=!in;}
        return in;}
    int gi(float v)const{return std::max(0,std::min(w_-1,(int)v));}
    int gc(float v,int hi)const{return std::max(0,std::min(hi-1,(int)v));}
    std::vector<Cell>c_;};

struct TerrainStats{
    float water=0,wet=0,forest=0,grass=0,farm=0,park=0,urban=0,road=0,river=0;
    float meanFood=0,meanCover=0;
};

static TerrainStats summarizeTerrain(const Grid& g){
    TerrainStats s;
    float n=(float)(g.w_*g.h_);
    if(n<=0)return s;
    for(int y=0;y<g.h_;y++)for(int x=0;x<g.w_;x++){
        const Cell& c=g.at(x,y);
        bool hasWater=(c.mask&tkB(TK::Water))!=0;
        bool hasLand=(c.mask&tkB(TK::Forest))||(c.mask&tkB(TK::Grass))||
                     (c.mask&tkB(TK::Park))||(c.mask&tkB(TK::Farm))||
                     (c.mask&tkB(TK::Urban))||(c.mask&tkB(TK::Wet));
        if(c.mask&tkB(TK::Water))s.water+=1;
        if(c.mask&tkB(TK::Wet))s.wet+=1;
        if(c.mask&tkB(TK::Forest))s.forest+=1;
        if(c.mask&tkB(TK::Grass))s.grass+=1;
        if(c.mask&tkB(TK::Farm))s.farm+=1;
        if(c.mask&tkB(TK::Park))s.park+=1;
        if(c.mask&tkB(TK::Urban))s.urban+=1;
        if(c.mask&tkB(TK::Road))s.road+=1;
        if((c.mask&tkB(TK::River))&&!hasWater&&!hasLand)s.river+=1;
        s.meanFood+=c.food;
        s.meanCover+=c.cover;
    }
    s.water/=n;s.wet/=n;s.forest/=n;s.grass/=n;s.farm/=n;
    s.park/=n;s.urban/=n;s.road/=n;s.river/=n;
    s.meanFood/=n;s.meanCover/=n;
    return s;
}

static const RealismBenchmarkProfile& realismProfileForTerrain(const TerrainStats& t){
    std::string key="mixed";
    float urban=t.urban+t.road;
    float hydro=t.water+t.wet+t.river;
    float green=t.forest+t.grass+t.park+t.farm;
    if(urban>0.34f)key="urban";
    else if(hydro>0.34f)key="wetland";
    else if(green>0.55f&&urban<0.12f)key="wild";
    auto it=gRealismProfiles.find(key);
    if(it!=gRealismProfiles.end())return it->second;
    auto fallback=gRealismProfiles.find("mixed");
    if(fallback!=gRealismProfiles.end())return fallback->second;
    static RealismBenchmarkProfile kDefault=makeProfile("mixed",0.18f,0.60f,0.03f,0.90f,0.03f,0.22f,0.00f,0.40f,0.22f,0.35f);
    return kDefault;
}

static float bilerpElev(const ElevationGrid& eg,float u,float vNorth){
    if(!eg.ok||eg.n<2||eg.h.empty())return 0.0f;
    u=fc(u,0.0f,1.0f);
    vNorth=fc(vNorth,0.0f,1.0f);
    float fx=u*(eg.n-1),fy=vNorth*(eg.n-1);
    int x0=(int)floorf(fx),y0=(int)floorf(fy);
    int x1=std::min(eg.n-1,x0+1),y1=std::min(eg.n-1,y0+1);
    x0=std::max(0,x0);y0=std::max(0,y0);
    float tx=fx-x0,ty=fy-y0;
    auto at=[&](int x,int y){return eg.h[(size_t)y*eg.n+x];};
    float e00=at(x0,y0),e10=at(x1,y0),e01=at(x0,y1),e11=at(x1,y1);
    float e0=fl(e00,e10,tx),e1=fl(e01,e11,tx);
    return fl(e0,e1,ty);
}

static float applyElevationToGrid(Grid& grid,const ElevationGrid& eg){
    if(!eg.ok||eg.n<3)return 0.0f;
    float du=1.0f/std::max(12,grid.w_);
    float dv=1.0f/std::max(12,grid.h_);
    float relief=std::max(20.0f,eg.maxM-eg.minM);
    float slopeSum=0.0f;
    int slopeN=0;
    for(int y=0;y<grid.h_;y++)for(int x=0;x<grid.w_;x++){
        float u=((float)x+0.5f)/(float)grid.w_;
        float vN=1.0f-(((float)y+0.5f)/(float)grid.h_);
        float eL=bilerpElev(eg,u-du,vN),eR=bilerpElev(eg,u+du,vN);
        float eD=bilerpElev(eg,u,vN-dv),eU=bilerpElev(eg,u,vN+dv);
        float gmag=sqrtf((eR-eL)*(eR-eL)+(eU-eD)*(eU-eD))*0.5f;
        float sN=fc(gmag/(relief*0.10f),0.0f,1.0f);
        Cell& c=grid.at(x,y);
        c.slope=std::max(c.slope,sN);
        bool isWater=(c.mask&tkB(TK::Water))!=0;
        if(!isWater){
            c.speed*=fl(1.0f,0.66f,sN);
            c.risk=std::min(1.0f,c.risk+0.22f*sN);
            c.food*=fl(1.0f,0.82f,sN);
        }
        slopeSum+=c.slope;
        slopeN++;
    }
    return slopeN>0?slopeSum/slopeN:0.0f;
}

static EnvContext buildEnvContext(const BBox& bb,LatLon center,const Grid& grid,
    const std::optional<ElevationStats>& elevOverride=std::nullopt,
    const std::optional<WeatherStats>& weatherOverride=std::nullopt){
    EnvContext env;
    env.elev=elevOverride?*elevOverride:fetchElevationStats(bb);
    env.weather=weatherOverride?*weatherOverride:fetchWeatherStats(center);
    env.season=seasonalFactor(center.lat);

    TerrainStats ts=summarizeTerrain(grid);
    env.riverFrac=ts.river;
    env.waterFrac=ts.water;
    env.forestFrac=ts.forest;
    env.grassFrac=ts.grass;

    float terrainProd=0.35f*ts.grass+0.25f*ts.forest+0.18f*ts.wet+0.12f*ts.park+0.10f*ts.farm;
    float foodProxy=fc(ts.meanFood,0.0f,1.0f);
    float hydro=fc(ts.water+1.1f*ts.river+0.7f*ts.wet,0.0f,1.0f);
    float tempFac=1.0f,precipFac=1.0f;
    if(env.weather.ok){
        tempFac=fc(1.0f-std::abs(env.weather.tempC-18.0f)/28.0f,0.60f,1.12f);
        precipFac=fc(0.85f+0.06f*env.weather.precipMm,0.85f,1.16f);
    }
    env.productivity=fc((0.55f*terrainProd+0.45f*foodProxy)*(0.80f+0.20f*hydro)
                        *env.season*tempFac*precipFac,0.55f,1.65f);
    return env;
}

static void parseOverpass(const std::string& raw,const GeoProj& proj,
    std::vector<OPoly>& polys,std::vector<OLine>& lines){
    auto j=json::parse(raw,nullptr,false);
    if(j.is_discarded()||!j.contains("elements"))return;
    for(auto& el:j["elements"]){
        if(!el.contains("tags")||!el.contains("geometry"))continue;
        TK k=classifyTags(el["tags"]);if(k==TK::Unk)continue;
        std::vector<Vec2>pts;
        bool anyInside=false;
        for(auto& g:el["geometry"]){
            if(!g.contains("lat")||!g.contains("lon"))continue;
            Vec2 uv=proj.toUV({g["lat"].get<double>(),g["lon"].get<double>()});
            if(uv.x>=0.0f&&uv.x<=1.0f&&uv.y>=0.0f&&uv.y<=1.0f)anyInside=true;
            pts.push_back(uv);}
        if(pts.size()<2)continue;
        if(!anyInside){
            bool nearBox=false;
            for(const auto& p:pts){
                if(p.x>=-0.08f&&p.x<=1.08f&&p.y>=-0.08f&&p.y<=1.08f){nearBox=true;break;}
            }
            if(!nearBox)continue;
        }
        bool closed=pts.size()>=4&&
            fabsf(pts.front().x-pts.back().x)<1e-5f&&
            fabsf(pts.front().y-pts.back().y)<1e-5f;
        if(k==TK::Road||k==TK::River){
            OLine ln;ln.k=k;ln.pts=std::move(pts);ln.thick=0.0018f;
            if(k==TK::Road&&el["tags"].contains("highway")&&el["tags"]["highway"].is_string()){
                std::string hw=el["tags"]["highway"].get<std::string>();
                if(hw=="motorway"||hw=="trunk")ln.thick=0.004f;
                else if(hw=="primary"||hw=="secondary")ln.thick=0.003f;}
            if(k==TK::River&&el["tags"].contains("waterway")&&el["tags"]["waterway"].is_string()){
                if((el["tags"].contains("tunnel")&&el["tags"]["tunnel"].is_string()&&
                    el["tags"]["tunnel"].get<std::string>()=="yes")||
                   (el["tags"].contains("covered")&&el["tags"]["covered"].is_string()&&
                    el["tags"]["covered"].get<std::string>()=="yes"))
                    continue;
                ln.thick=0.0012f;
                std::string ww=el["tags"]["waterway"].get<std::string>();
                if(ww=="river")ln.thick=0.0018f;
                else if(ww=="canal")ln.thick=0.0015f;
                else if(ww=="stream")ln.thick=0.0009f;
            }
            lines.push_back(std::move(ln));
        }else if(closed)polys.push_back({k,std::move(pts)});}}

static std::optional<std::string> fetchOverpass(const BBox& bb,long requestTimeoutSec=40,
    bool quickMode=false){
    std::string bbs=overpassBB(bb);
    auto mkQuery=[&](bool includeUrban,bool includeRoads){
        std::ostringstream q;
        q<<"[out:json][timeout:"<<requestTimeoutSec<<"][bbox:"<<bbs<<"];(";
        q<<"way[\"natural\"=\"water\"];relation[\"natural\"=\"water\"];";
        q<<"way[\"water\"=\"lake\"];way[\"waterway\"=\"riverbank\"];";
        q<<"way[\"natural\"=\"wetland\"];relation[\"natural\"=\"wetland\"];";
        q<<"way[\"landuse\"=\"forest\"];relation[\"landuse\"=\"forest\"];";
        q<<"way[\"natural\"=\"wood\"];relation[\"natural\"=\"wood\"];";
        q<<"way[\"natural\"~\"grassland|scrub|heath|fell|shrubland\"];";
        q<<"relation[\"natural\"~\"grassland|scrub|heath|fell|shrubland\"];";
        q<<"way[\"landuse\"~\"meadow|grass|recreation_ground|village_green|allotments\"];";
        q<<"relation[\"landuse\"~\"meadow|grass|recreation_ground|village_green|allotments\"];";
        q<<"way[\"landuse\"~\"farmland|orchard|vineyard|plant_nursery\"];";
        q<<"way[\"waterway\"~\"river|canal|stream\"];";
        q<<"way[\"leisure\"=\"park\"];relation[\"leisure\"=\"park\"];";
        q<<"way[\"leisure\"=\"nature_reserve\"];relation[\"leisure\"=\"nature_reserve\"];";
        q<<"way[\"leisure\"=\"garden\"];";
        q<<"way[\"boundary\"=\"national_park\"];relation[\"boundary\"=\"national_park\"];";
        q<<"way[\"boundary\"=\"protected_area\"];relation[\"boundary\"=\"protected_area\"];";
        if(includeUrban){
            q<<"way[\"landuse\"~\"residential|commercial|industrial|retail|construction|garages\"];";
            q<<"relation[\"landuse\"~\"residential|commercial|industrial|retail|construction|garages\"];";
            q<<"way[\"building\"][\"building\"!=\"no\"];";
            q<<"way[\"building:part\"];";
        }
        if(includeRoads){
            // Limiting roads to major classes avoids huge payloads in dense cities.
            q<<"way[\"highway\"~\"motorway|trunk|primary|secondary|tertiary\"];";
        }
        q<<");out geom;";
        return q.str();
    };
    auto isJson=[&](const std::string& body){
        for(char c:body){
            if(std::isspace((unsigned char)c))continue;
            return c=='{'||c=='[';
        }
        return false;
    };
    std::vector<std::string>hdrs={"Content-Type: application/x-www-form-urlencoded",
                                  "Accept: application/json"};
    std::vector<std::string>variants={
        mkQuery(true,true),
        mkQuery(false,true),
        mkQuery(false,false)
    };
    std::vector<const char*>eps={
        "https://overpass-api.de/api/interpreter",
        "https://overpass.kumi.systems/api/interpreter",
        "https://overpass.openstreetmap.fr/api/interpreter"
    };
    auto raceVariant=[&](const std::string& body,size_t qi)->std::optional<std::string>{
        struct Req{
            CURL* easy=nullptr;
            curl_slist* hlist=nullptr;
            const char* ep=nullptr;
            std::string resp;
        };
        CURLM* multi=curl_multi_init();
        if(!multi)return std::nullopt;
        std::vector<Req> reqs(eps.size());
        int active=0;
        for(size_t i=0;i<eps.size();i++){
            Req& rq=reqs[i];
            rq.ep=eps[i];
            rq.easy=curl_easy_init();
            if(!rq.easy)continue;
            for(const auto& h:hdrs)rq.hlist=curl_slist_append(rq.hlist,h.c_str());
            curl_easy_setopt(rq.easy,CURLOPT_URL,rq.ep);
            curl_easy_setopt(rq.easy,CURLOPT_USERAGENT,kUA.c_str());
            curl_easy_setopt(rq.easy,CURLOPT_WRITEFUNCTION,writeCb);
            curl_easy_setopt(rq.easy,CURLOPT_WRITEDATA,&rq.resp);
            curl_easy_setopt(rq.easy,CURLOPT_POST,1L);
            curl_easy_setopt(rq.easy,CURLOPT_POSTFIELDS,body.c_str());
            curl_easy_setopt(rq.easy,CURLOPT_POSTFIELDSIZE,(long)body.size());
            curl_easy_setopt(rq.easy,CURLOPT_FOLLOWLOCATION,1L);
            curl_easy_setopt(rq.easy,CURLOPT_TIMEOUT,requestTimeoutSec);
            curl_easy_setopt(rq.easy,CURLOPT_NOSIGNAL,1L);
            if(rq.hlist)curl_easy_setopt(rq.easy,CURLOPT_HTTPHEADER,rq.hlist);
            curl_multi_add_handle(multi,rq.easy);
            active++;
        }
        auto cleanup=[&](){
            for(auto& rq:reqs){
                if(rq.easy){
                    curl_multi_remove_handle(multi,rq.easy);
                    curl_easy_cleanup(rq.easy);
                    rq.easy=nullptr;
                }
                if(rq.hlist){
                    curl_slist_free_all(rq.hlist);
                    rq.hlist=nullptr;
                }
            }
            curl_multi_cleanup(multi);
        };
        if(active==0){cleanup();return std::nullopt;}

        int running=0;
        if(curl_multi_perform(multi,&running)!=CURLM_OK){cleanup();return std::nullopt;}
        while(running>0||active>0){
            int nfds=0;
            if(curl_multi_poll(multi,nullptr,0,450,&nfds)!=CURLM_OK)break;
            if(curl_multi_perform(multi,&running)!=CURLM_OK)break;
            int nmsg=0;
            for(CURLMsg* msg=curl_multi_info_read(multi,&nmsg);msg;msg=curl_multi_info_read(multi,&nmsg)){
                if(msg->msg!=CURLMSG_DONE)continue;
                int idx=-1;
                for(int i=0;i<(int)reqs.size();i++)if(reqs[i].easy==msg->easy_handle){idx=i;break;}
                if(idx<0)continue;
                Req& rq=reqs[(size_t)idx];
                long st=0;curl_easy_getinfo(rq.easy,CURLINFO_RESPONSE_CODE,&st);
                bool ok=msg->data.result==CURLE_OK&&st==200&&isJson(rq.resp);
                if(ok){
                    std::string out=rq.resp;
                    cleanup();
                    return out;
                }
                if(msg->data.result!=CURLE_OK){
                    logW(std::string("Overpass ")+rq.ep+" variant "+std::to_string(qi+1)+" -> 0");
                    logW("curl: "+std::string(curl_easy_strerror(msg->data.result)));
                }else{
                    logW(std::string("Overpass ")+rq.ep+" variant "+std::to_string(qi+1)+
                         " -> "+std::to_string(st));
                }
                if(rq.easy){
                    curl_multi_remove_handle(multi,rq.easy);
                    curl_easy_cleanup(rq.easy);
                    rq.easy=nullptr;
                }
                active--;
            }
        }
        cleanup();
        return std::nullopt;
    };
    size_t variantN=quickMode?std::min<size_t>(1,variants.size()):variants.size();
    for(size_t qi=0;qi<variantN;qi++){
        std::string body="data="+urlEnc(variants[qi]);
        if(auto raw=raceVariant(body,qi))return raw;
    }
    return std::nullopt;}

// ============================================================
// Density map (GBIF sightings → spawn probability)
// ============================================================
class Density{
public:
    Density(int w,int h):w_(w),h_(h),d_(w*h,0){}
    void splat(Vec2 p,float sig,float wt=1){
        float fx=p.x*w_,fy=p.y*h_;
        int cx=(int)fx,cy=(int)fy,r=std::max(1,(int)ceil(3*sig));
        float inv=1/(2*sig*sig+1e-6f);
        for(int dy=-r;dy<=r;dy++)for(int dx=-r;dx<=r;dx++){
            int ix=cx+dx,iy=cy+dy;
            if(ix<0||iy<0||ix>=w_||iy>=h_)continue;
            float ddx=(ix+.5f)-fx,ddy=(iy+.5f)-fy;
            d_[iy*w_+ix]+=wt*expf(-(ddx*ddx+ddy*ddy)*inv);}}
    void addCell(int x,int y,float v){if(x>=0&&y>=0&&x<w_&&y<h_)d_[y*w_+x]+=v;}
    void normalize(){float mx=0;for(float v:d_)mx=std::max(mx,v);
                     if(mx>1e-9f)for(auto& v:d_)v/=mx;}
    const std::vector<float>& raw()const{return d_;}
    int w()const{return w_;}int h()const{return h_;}
private:
    int w_,h_;std::vector<float>d_;};

static Vec2 sampleDensity(const Density& df,std::mt19937& rng){
    const auto& d=df.raw();
    double sum=0;for(float v:d)sum+=std::max(0.0,(double)v);
    std::uniform_real_distribution<double>uni(0,std::max(1e-9,sum));
    double r=uni(rng);int idx=0;
    for(size_t i=0;i<d.size();i++){r-=std::max(0.0,(double)d[i]);if(r<=0){idx=(int)i;break;}}
    int x=idx%df.w(),y=idx/df.w();
    std::uniform_real_distribution<float>jit(0,1);
    return Vec2((x+jit(rng))/df.w(),(y+jit(rng))/df.h());}

static Density buildDensityFromGBIF(const BBox& bb,const GeoProj& proj,
    const std::string& sciName,int mapRes,int limit=300){
    Density df(mapRes,mapRes);
    std::string cDir="cache/gbif";
    std::string key="gbif4_"+hex64(fnv64(sciName+wktPoly(bb)));
    std::optional<std::string> raw=diskGet(cDir,key);
    if(!raw){
        std::ostringstream url;
        url<<"https://api.gbif.org/v1/occurrence/search?"
           <<"scientificName="<<urlEnc(sciName)
           <<"&hasCoordinate=true&hasGeospatialIssue=false&basisOfRecord=HUMAN_OBSERVATION"
           <<"&year=2018,2026&limit="<<limit<<"&offset=0"
           <<"&geometry="<<urlEnc(wktPoly(bb));
        auto r=httpGet(url.str(),{"Accept: application/json"},25);
        if(r&&r->status==200){raw=r->body;diskPut(cDir,key,*raw);}
        else{logW("GBIF fetch fail: "+sciName);return df;}}
    auto j=json::parse(*raw,nullptr,false);
    int sampled=0;
    if(!j.is_discarded()&&j.contains("results")){
        for(auto& rec:j["results"]){
            if(!rec.contains("decimalLatitude")||!rec.contains("decimalLongitude"))continue;
            Vec2 uv=proj.toUV({rec["decimalLatitude"].get<double>(),
                               rec["decimalLongitude"].get<double>()});
            if(uv.x>=0&&uv.x<=1&&uv.y>=0&&uv.y<=1){
                df.splat(uv,sampled<30?7.f:4.5f);sampled++;
            }}}
    logI(sciName+" -> "+std::to_string(sampled)+" sampled points (cap "+std::to_string(limit)+")");
    df.normalize();
    return df;}

static float habitatAffinity(const SpeciesInfo& sp,const Cell& c){
    bool W=(c.mask&tkB(TK::Water))!=0;
    bool Wt=(c.mask&tkB(TK::Wet))!=0;
    bool F=(c.mask&tkB(TK::Forest))!=0;
    bool G=(c.mask&tkB(TK::Grass))!=0;
    bool P=(c.mask&tkB(TK::Park))!=0;
    bool U=(c.mask&tkB(TK::Urban))!=0;
    bool R=(c.mask&tkB(TK::Road))!=0;
    bool Rv=(c.mask&tkB(TK::River))!=0;

    float s=0.10f+sp.prefFood*c.food+sp.prefCover*c.cover+sp.prefWater*c.water;
    if(sp.body==BodyType::Aerial){
        s+=(P?0.18f:0.0f)+(G?0.08f:0.0f)+(Wt?0.06f:0.0f);
        if(U)s+=0.05f;
    }else if(sp.body==BodyType::Mammal){
        s+=(F?0.22f:0.0f)+(P?0.10f:0.0f)+(G?0.06f:0.0f);
        if(U)s-=0.20f;
    }else if(sp.body==BodyType::Reptile){
        s+=(Wt?0.20f:0.0f)+(Rv?0.18f:0.0f)+(F?0.05f:0.0f);
        if(U)s-=0.24f;
    }
    s-=sp.humanAvoid*c.human*0.35f;
    s-=sp.slopeCost*c.slope*0.24f;
    if(R)s-=sp.humanAvoid*0.15f;
    if(W&&sp.waterCross<0.5f)s-=fl(0.20f,1.15f,1.0f-sp.waterCross);
    return s;
}

static Density buildHabitatFallback(const Grid& grid,int mapRes,const SpeciesInfo& sp){
    Density df(mapRes,mapRes);
    for(int y=0;y<mapRes;y++)for(int x=0;x<mapRes;x++){
        Vec2 p((x+.5f)/mapRes,(y+.5f)/mapRes);
        Cell c=grid.sample(p);
        float s=habitatAffinity(sp,c);
        if((c.mask&tkB(TK::Road))!=0)s-=sp.rdAv*0.5f;
        if((c.mask&tkB(TK::Water))!=0&&sp.prefWater<0.5f&&sp.waterCross<0.45f)s-=2;
        if(s>0)df.addCell(x,y,s);}
    df.normalize();
    return df;}

static Density buildPredatorSpawnDensity(const std::vector<Density>& densities,
    const std::vector<SpeciesInfo>& species,int mapRes){
    Density out(mapRes,mapRes);
    bool havePrey=false;
    for(int si=0;si<(int)species.size();si++){
        if(species[si].role==Role::Predator)continue;
        havePrey=true;
        const auto& raw=densities[si].raw();
        for(int y=0;y<mapRes;y++)for(int x=0;x<mapRes;x++)
            out.addCell(x,y,raw[y*mapRes+x]);
    }
    if(!havePrey){
        for(int y=0;y<mapRes;y++)for(int x=0;x<mapRes;x++)out.addCell(x,y,1.0f);
    }
    out.normalize();
    return out;
}

// ============================================================
// Boid simulation
// ============================================================
struct Agent{
    uint32_t id = 0;    // stable runtime identifier for telemetry rows
    int   spIdx   = 0;   // index into species array
    int   units   = 1;   // represented individuals for weighted population mode
    Vec2  pos,vel,home;
    float terrR   = 0.22f;
    float hunger  = 0.2f;
    float energy  = 0.85f;
    float stamina = 1.0f;
    float feedCd  = 0.0f; // prey feeding cadence timer (sim seconds)
    float killCd  = 0.0f; // predator handling/digestion cooldown (sim seconds)
    float attackCd = 0.0f; // predator attack-attempt cooldown
    float chaseFatigue = 0.0f; // predator pursuit fatigue [0,1]
    float killBudget = 0.0f; // predator successful-kill credit bucket
    float ageNorm = 0.35f; // normalized life progress [0,1+]
    float reproCd = 0.0f; // reproduction cooldown
    Vec2 memFoodPos;
    Vec2 memSafePos;
    Vec2 memPreyPos;
    float memFoodQ = 0.0f;
    float memSafeQ = 0.0f;
    float memPreyQ = 0.0f;
    float stateT  = 0.0f; // seconds in current behaviour state
    float stateDecideCd = 0.0f; // interval timer for stochastic state decisions
    float stateSpdMul = 1.0f;   // sampled step-length kernel multiplier
    float stateTurnMul = 1.0f;  // sampled turning kernel multiplier
    BehaviourState state = BehaviourState::Forage;
    float wandAng = 0.0f;
    uint8_t lodPhase = 0;
    bool  alive   = true;};

static float wrapPi(float a){
    while(a>kPi)a-=2.0f*kPi;
    while(a<-kPi)a+=2.0f*kPi;
    return a;
}

struct SimMetrics{
    double detectAttempts=0.0;
    double detectHits=0.0;
    double predAttempts=0.0;
    double predKills=0.0;
    double turnDegSum=0.0;
    double turnSamples=0.0;
    double speedNormSum=0.0;
    double speedSamples=0.0;
};

static SimMetrics simMetricsDiff(const SimMetrics& a,const SimMetrics& b){
    SimMetrics d;
    d.detectAttempts=a.detectAttempts-b.detectAttempts;
    d.detectHits=a.detectHits-b.detectHits;
    d.predAttempts=a.predAttempts-b.predAttempts;
    d.predKills=a.predKills-b.predKills;
    d.turnDegSum=a.turnDegSum-b.turnDegSum;
    d.turnSamples=a.turnSamples-b.turnSamples;
    d.speedNormSum=a.speedNormSum-b.speedNormSum;
    d.speedSamples=a.speedSamples-b.speedSamples;
    return d;
}

struct SHash{
    int cells;
    std::vector<std::vector<int>>bkts;
    explicit SHash(int c):cells(c),bkts(c*c){}
    void clear(){for(auto& b:bkts)b.clear();}
    int key(Vec2 p)const{
        int x=(int)fc(p.x*cells,0,(float)(cells-1));
        int y=(int)fc(p.y*cells,0,(float)(cells-1));
        return y*cells+x;}
    void ins(Vec2 p,int i){bkts[key(p)].push_back(i);}
    template<class F>void forN(Vec2 p,int r,F fn)const{
        int cx=(int)fc(p.x*cells,0,(float)(cells-1));
        int cy=(int)fc(p.y*cells,0,(float)(cells-1));
        for(int dy=-r;dy<=r;dy++)for(int dx=-r;dx<=r;dx++){
            int x=cx+dx,y=cy+dy;
            if(x<0||y<0||x>=cells||y>=cells)continue;
            for(int i:bkts[y*cells+x])fn(i);}}};

static Vec2 sampleISSFDir(const Grid& g,Vec2 from,Vec2 heading,float rad,std::mt19937& rng,
    const std::function<float(const Cell&,float)>& score){
    static const std::array<Vec2,12> D={{
        Vec2(1,0),Vec2(0.866f,0.5f),Vec2(0.5f,0.866f),Vec2(0,1),
        Vec2(-0.5f,0.866f),Vec2(-0.866f,0.5f),Vec2(-1,0),Vec2(-0.866f,-0.5f),
        Vec2(-0.5f,-0.866f),Vec2(0,-1),Vec2(0.5f,-0.866f),Vec2(0.866f,-0.5f)
    }};
    Vec2 h=vl2(heading)>1e-12f?vn(heading):Vec2(1,0);
    std::array<float,12> lw{};
    float mx=-1e9f;
    for(size_t i=0;i<D.size();i++){
        Vec2 p(fc(from.x+D[i].x*rad,0,1),fc(from.y+D[i].y*rad,0,1));
        float persist=vd(h,D[i]); // [-1,1]
        float s=score(g.sample(p),persist);
        lw[i]=s;mx=std::max(mx,s);
    }
    std::array<float,12> w{};
    float sum=0.0f;
    for(size_t i=0;i<D.size();i++){
        w[i]=expf((lw[i]-mx)*1.7f);
        sum+=w[i];
    }
    if(sum<=1e-12f)return D[0];
    std::uniform_real_distribution<float>u(0.0f,sum);
    float r=u(rng);
    for(size_t i=0;i<D.size();i++){
        r-=w[i];
        if(r<=0.0f)return D[i];
    }
    return D.back();
}

static void updateSim(std::vector<Agent>& agents,
    const std::vector<SpeciesInfo>& species,
    const Grid& grid,SHash& sh,float dt,float simDayFrac,std::mt19937& rng,
    uint64_t simTick,
    std::vector<int>& predKills,std::vector<float>& homeDistAccum,std::vector<float>& homeDistSamples,
    SimMetrics& metrics){
    sh.clear();
    for(int i=0;i<(int)agents.size();i++)if(agents[i].alive)sh.ins(agents[i].pos,i);
    std::uniform_real_distribution<float>rndF(-1,1);
    std::uniform_real_distribution<float>rnd01(0,1);
    auto bounce=[](float& p,float& vv,float lo,float hi){
        if(p<lo){p=lo+(lo-p)*0.5f;vv=fabsf(vv)*0.4f;}
        if(p>hi){p=hi-(p-hi)*0.5f;vv=-fabsf(vv)*0.4f;}
    };

    for(int i=0;i<(int)agents.size();i++){
        Agent& a=agents[i];if(!a.alive)continue;
        const SpeciesInfo& sp=species[a.spIdx];
        bool isPred=(sp.role==Role::Predator);
        bool isAerial=(sp.body==BodyType::Aerial);
        Cell tc=grid.sample(a.pos);
        Vec2 oldVel=a.vel;
        a.stateT+=dt;
        if(a.stateDecideCd>0.0f)a.stateDecideCd=std::max(0.0f,a.stateDecideCd-dt);
        float actF=activityFactor(sp.activity,simDayFrac);
        float lifeDays=std::max(120.0f,sp.lifespanDays);
        a.ageNorm=fc(a.ageNorm+dt/(86400.0f*lifeDays),0.0f,1.6f);
        float matN=fc(sp.maturityDays/lifeDays,0.05f,0.65f);
        float juvenileN=fc((matN-a.ageNorm)/std::max(0.05f,matN),0.0f,1.0f);
        float seniorN=fc((a.ageNorm-0.78f)/0.22f,0.0f,1.0f);
        float ageSpdMul=fc(1.0f-0.18f*juvenileN-0.28f*seniorN,0.50f,1.08f);
        float ageForceMul=fc(1.0f-0.14f*juvenileN-0.22f*seniorN,0.55f,1.08f);
        a.memFoodQ=std::max(0.0f,a.memFoodQ-dt*0.0022f);
        a.memSafeQ=std::max(0.0f,a.memSafeQ-dt*0.0018f);
        a.memPreyQ=std::max(0.0f,a.memPreyQ-dt*0.0028f);
        if(a.feedCd>0.0f)a.feedCd=std::max(0.0f,a.feedCd-dt);
        if(isPred&&a.attackCd>0.0f)a.attackCd=std::max(0.0f,a.attackCd-dt);
        if(tc.food>0.58f&&tc.risk<0.72f){
            a.memFoodPos=a.pos;
            a.memFoodQ=std::max(a.memFoodQ,fc(tc.food*fl(0.9f,1.15f,1.0f-tc.human),0.0f,1.0f));
        }
        if(tc.cover>0.42f&&tc.risk<0.42f){
            a.memSafePos=a.pos;
            a.memSafeQ=std::max(a.memSafeQ,fc(tc.cover*fl(1.0f,0.85f,tc.human),0.0f,1.0f));
        }

        // hunger / energy / stamina
        float spd=vl(a.vel);
        float metabRate=(isPred?0.0009f:0.00045f)*sp.basalMetabolism*fl(0.75f,1.15f,actF);
        metabRate*=fl(1.0f,1.12f,juvenileN)*fl(1.0f,0.92f,seniorN);
        float locomotionCost=fc(spd/(sp.maxSpd+1e-9f),0.0f,1.8f)*0.0010f*sp.staminaUse;
        locomotionCost*=fl(1.0f,1.08f,seniorN);
        a.energy=fc(a.energy-dt*(metabRate+locomotionCost),0,1);
        float hungerRate=(isPred?0.008f:0.004f)*fl(0.70f,1.08f,actF)
                        *fl(1.0f,0.88f,sp.glide)*fl(0.85f,1.18f,1.0f-a.energy);
        hungerRate*=fl(1.0f,1.10f,juvenileN)*fl(1.0f,0.94f,seniorN);
        a.hunger=fc(a.hunger+dt*hungerRate,0,1);
        float sprint=fc(spd/(sp.maxSpd+1e-9f)-0.65f,0,1);
        a.stamina=fc(a.stamina-dt*0.12f*sprint*sp.staminaUse,0,1);
        if(isPred&&a.killCd>0)a.killCd=std::max(0.0f,a.killCd-dt);
        if(isPred){
            float gain=sp.killBudgetPerDay*dt/86400.0f;
            gain*=fl(0.72f,1.12f,actF)*fl(0.78f,1.18f,a.hunger);
            float cap=std::max(0.30f,sp.killBudgetPerDay*1.35f);
            a.killBudget=fc(a.killBudget+gain,0.0f,cap);
        }
        float recCover=fl(tc.cover,0.3f+0.7f*tc.cover,1.0f-sp.glide*0.8f);
        if(spd<sp.maxSpd*0.25f)a.stamina=fc(a.stamina+dt*0.12f*(0.3f+0.7f*recCover)*sp.staminaRec,0,1);
        if(!isPred&&a.feedCd<=0.0f&&tc.food>0.20f&&a.hunger>0.16f){
            float bite=(0.10f+0.14f*tc.food)*fl(0.8f,1.15f,1.0f-a.energy);
            a.hunger=fc(a.hunger-bite,0,1);
            a.energy=fc(a.energy+bite*0.95f,0,1);
            a.feedCd=sp.feedIntervalSec*fl(0.75f,1.20f,rnd01(rng));
        }
        if(!isPred&&tc.food>0.08f)a.energy=fc(a.energy+dt*0.035f*tc.food,0,1);
        if(a.energy<0.08f)a.stamina=fc(a.stamina-dt*0.08f,0,1);

        int lodInterval=1;
        if(!isPred){
            bool dangerNear=false;
            float dR=sp.vis*1.35f,dR2=dR*dR;
            sh.forN(a.pos,2,[&](int j){
                if(dangerNear||j==i)return;
                const Agent& b=agents[j];if(!b.alive)return;
                if(species[b.spIdx].role!=Role::Predator)return;
                if(vl2(b.pos-a.pos)<dR2)dangerNear=true;
            });
            float edge=std::min(std::min(a.pos.x,1.0f-a.pos.x),std::min(a.pos.y,1.0f-a.pos.y));
            bool calm=a.state!=BehaviourState::Evade&&a.state!=BehaviourState::Transit
                     &&a.hunger<0.75f&&a.energy>0.32f&&edge>0.07f;
            if(!dangerNear&&calm){
                lodInterval=(a.state==BehaviourState::Rest?3:2);
                if(a.energy>0.75f&&a.hunger<0.45f&&tc.risk<0.45f)lodInterval=3;
            }
        }
        if(lodInterval>1&&((simTick+a.lodPhase)%lodInterval)!=0){
            float drag=fl(0.92f,0.985f,sp.glide);
            a.vel*=drag;
            float mSpdLite=sp.maxSpd*fl(0.45f,1.0f,a.stamina)*fl(0.58f,1.0f,a.energy);
            mSpdLite*=ageSpdMul;
            float slopeMove=isAerial?fl(1.0f,0.95f,tc.slope)
                                    :fl(1.0f,1.0f-0.45f*sp.slopeCost,tc.slope);
            float humanMove=fl(1.0f,1.0f-0.22f*sp.humanAvoid,tc.human);
            mSpdLite*=fc(slopeMove*humanMove,0.45f,1.05f);
            float vLite=vl(a.vel);
            if(vLite>mSpdLite&&vLite>1e-9f)a.vel=vn(a.vel)*mSpdLite;
            a.pos+=a.vel*dt;
            bounce(a.pos.x,a.vel.x,0.005f,0.995f);
            bounce(a.pos.y,a.vel.y,0.005f,0.995f);
            float w=(float)std::max(1,a.units);
            homeDistAccum[a.spIdx]+=vl(a.pos-a.home)*w;
            homeDistSamples[a.spIdx]+=w;
            metrics.speedNormSum+=fc(vLite/(sp.maxSpd+1e-6f),0.0f,2.0f);
            metrics.speedSamples+=1.0;
            continue;
        }

        float terrainSpeed=fl(tc.speed,1.0f,sp.glide);
        float slopeMove=isAerial?fl(1.0f,0.95f,tc.slope)
                                :fl(1.0f,1.0f-0.45f*sp.slopeCost,tc.slope);
        float humanMove=fl(1.0f,1.0f-0.22f*sp.humanAvoid,tc.human);
        terrainSpeed*=fc(slopeMove*humanMove,0.42f,1.08f);
        float mSpdBase=sp.maxSpd*terrainSpeed*fl(0.5f,1,a.stamina)*ageSpdMul;
        mSpdBase*=fl(0.50f,1.08f,a.energy);
        if(a.hunger>0.75f)mSpdBase*=fl(1,1.35f,(a.hunger-0.75f)/0.25f);
        float coverVis=fc(tc.cover*fl(0.5f,0.18f,sp.glide),0,0.45f);
        float vision=sp.vis*(1-coverVis)*fl(0.72f,1.18f,actF)*fl(1.0f,0.84f,tc.human);

        // neighbour scan
        Vec2 coh(0,0),ali(0,0),sep(0,0),threatAv(0,0),preyPur(0,0);
        int sN=0;Vec2 sPos(0,0),sVel(0,0);
        float npd2=1e30f;Vec2 npPos(0,0);float npPref=1.0f;
        float nR2=sp.nR*sp.nR,sR2=sp.sR*sp.sR,vR2=vision*vision;
        int neighR=isPred?(isAerial?4:3):(isAerial?3:2);
        if(sp.social==SocialType::Solitary)neighR=std::max(1,neighR-1);
        else if(sp.social==SocialType::Flock||sp.social==SocialType::Pack)neighR=std::min(6,neighR+1);

        sh.forN(a.pos,neighR,[&](int j){
            if(j==i)return;
            const Agent& b=agents[j];if(!b.alive)return;
            const SpeciesInfo& bsp=species[b.spIdx];
            Vec2 dv=b.pos-a.pos;float d2=vl2(dv);if(d2<1e-12f)return;
            // flock with same species
            if(b.spIdx==a.spIdx){
                if(d2<nR2){sN++;sPos+=b.pos;sVel+=b.vel;}
                if(d2<sR2)sep-=vn(dv)*(1/std::max(1e-6f,sqrtf(d2)));}
            // prey flees from predators
            if(!isPred&&bsp.role==Role::Predator&&d2<vR2){
                float motion=fc(vl(b.vel)/(bsp.maxSpd+1e-6f),0.0f,1.6f);
                float pDet=expf(-2.3f*sqrtf(d2)/(vision+1e-6f))
                          *fl(1.0f,0.42f,tc.cover)
                          *fl(0.74f,1.06f,actF)
                          *fl(0.82f,1.18f,motion)
                          *sp.detectScale;
                pDet=fc(pDet,0.0f,1.0f);
                metrics.detectAttempts+=1.0;
                metrics.detectHits+=pDet;
                if(rnd01(rng)<pDet)
                    threatAv-=vn(dv)*(1/std::max(1e-5f,d2))*fl(0.55f,1.30f,pDet);
            }
            // predators hunt herbivores + omnivores
            if(isPred&&d2<vR2&&canPredate(sp,bsp)){
                float pref=preyPreferenceWeight(sp,bsp)*preyMassFit(sp,bsp);
                float motion=fc(vl(b.vel)/(bsp.maxSpd+1e-6f),0.0f,1.6f);
                float pDet=expf(-2.1f*sqrtf(d2)/(vision+1e-6f))
                          *fl(1.0f,0.45f,tc.cover)
                          *fl(0.78f,1.05f,actF)
                          *fl(0.86f,1.15f,motion)
                          *sp.detectScale;
                pDet=fc(pDet,0.0f,1.0f);
                metrics.detectAttempts+=1.0;
                metrics.detectHits+=pDet;
                if(pDet<0.05f||rnd01(rng)>pDet)return;
                a.memPreyPos=b.pos;
                a.memPreyQ=std::max(a.memPreyQ,pDet*0.95f);
                float eff=d2/std::max(0.18f,pref*pDet);
                if(eff<npd2){npd2=eff;npPos=b.pos;npPref=pref;}
            }});

        float threat=vl(threatAv)>1e-6f?fc(vl(threatAv)*300,0,1):0;
        float panic=!isPred?threat:0.f;
        float chase=isPred&&npd2<1e29f
                   ?fc((0.52f*a.hunger+0.40f*(1-a.stamina)+0.20f*(1.0f-npPref)),0,1)
                   :0.f;
        float budgetNorm=!isPred?1.0f
                       :fc(a.killBudget/(0.25f+sp.killBudgetPerDay*0.55f),0.0f,1.0f);
        float huntReady=!isPred?1.f:
            (a.killCd<=0.f&&a.attackCd<=0.f&&a.hunger>0.35f&&budgetNorm>0.04f?1.0f:0.20f);
        if(isPred){
            float chaseDrive=std::max(chase,a.state==BehaviourState::Hunt?0.38f:0.0f);
            float fatUp=0.030f*sp.chaseFatigueGain*fl(0.42f,1.35f,chaseDrive);
            float fatDn=0.022f*sp.chaseFatigueRec*fl(0.55f,1.45f,1.0f-chaseDrive);
            a.chaseFatigue=fc(a.chaseFatigue+dt*(fatUp-fatDn),0.0f,1.0f);
            if(a.energy<0.22f)a.chaseFatigue=fc(a.chaseFatigue+dt*0.028f,0.0f,1.0f);
        }
        auto setState=[&](BehaviourState s){
            if(a.state!=s){a.state=s;a.stateT=0.0f;}
        };
        if(a.stateDecideCd<=0.0f){
            auto stateIdx=[](BehaviourState s){
                switch(s){
                case BehaviourState::Forage:return 0;
                case BehaviourState::Rest:return 1;
                case BehaviourState::Transit:return 2;
                case BehaviourState::Hunt:return 3;
                case BehaviourState::Evade:return 4;
                }
                return 0;
            };
            std::array<float,5>score{};
            float edge=std::min(std::min(a.pos.x,1.0f-a.pos.x),std::min(a.pos.y,1.0f-a.pos.y));
            score[0]=0.40f+1.35f*a.hunger+0.45f*tc.food+0.15f*(1.0f-tc.risk)
                    - 0.16f*sp.humanAvoid*tc.human-0.08f*sp.slopeCost*tc.slope;
            score[1]=0.20f+1.05f*(1.0f-a.energy)+0.90f*(1.0f-a.stamina)+0.25f*(1.0f-actF);
            score[2]=0.28f+0.55f*fc(a.stateT/90.0f,0.0f,1.0f)+0.35f*(1.0f-a.hunger)+0.25f*(1.0f-edge);
            score[3]=isPred?(0.32f+1.35f*a.hunger+0.75f*chase+0.62f*(npd2<1e29f?1.0f:0.0f))*huntReady:0.01f;
            score[4]=!isPred?(0.20f+2.2f*threat+0.60f*tc.risk):0.01f;
            if(!isPred)score[4]+=0.40f*sp.humanAvoid*tc.human;
            if(!isPred&&threat>0.35f)score[4]+=1.2f;
            if(isPred&&npd2<1e29f)score[3]+=0.95f*npPref;
            float mx=*std::max_element(score.begin(),score.end());
            float sum=0.0f;
            std::array<float,5>w{};
            for(int si=0;si<5;si++){
                w[(size_t)si]=expf((score[(size_t)si]-mx)*2.2f);
                sum+=w[(size_t)si];
            }
            float rSel=rnd01(rng)*std::max(1e-6f,sum);
            int pick=0;
            for(int si=0;si<5;si++){
                rSel-=w[(size_t)si];
                if(rSel<=0.0f){pick=si;break;}
            }
            BehaviourState next=(BehaviourState)pick;
            int prev=stateIdx(a.state);
            setState(next);
            if(prev!=pick){
                float bodyTurn=sp.body==BodyType::Aerial?0.72f:sp.body==BodyType::Mammal?1.0f:1.15f;
                float stateSpd=next==BehaviourState::Rest?0.52f:
                               next==BehaviourState::Forage?0.88f:
                               next==BehaviourState::Transit?1.12f:
                               next==BehaviourState::Hunt?1.18f:1.20f;
                float stateTurn=next==BehaviourState::Rest?0.65f:
                                next==BehaviourState::Forage?1.0f:
                                next==BehaviourState::Transit?0.92f:
                                next==BehaviourState::Hunt?1.08f:1.20f;
                a.stateSpdMul=fc(stateSpd+rndF(rng)*0.14f,0.45f,1.55f);
                a.stateTurnMul=fc(bodyTurn*stateTurn*(1.0f+rndF(rng)*0.16f),0.45f,1.65f);
            }
            a.stateDecideCd=fl(4.0f,12.0f,rnd01(rng))*fl(0.8f,1.35f,1.0f-a.energy);
        }

        float stSpd=1.0f,stCoh=1.0f,stAli=1.0f,stSep=1.0f,stThreat=1.0f,stPurs=1.0f,stWander=1.0f,stHome=1.0f;
        switch(a.state){
        case BehaviourState::Rest:
            stSpd=0.45f; stWander=0.22f; stHome=1.30f; stPurs=0.12f; stThreat=1.12f; break;
        case BehaviourState::Transit:
            stSpd=1.18f; stAli=1.22f; stCoh=0.78f; stHome=0.55f; stWander=0.85f; break;
        case BehaviourState::Hunt:
            stSpd=1.20f; stCoh=0.60f; stAli=0.82f; stPurs=1.35f; stHome=0.40f; stWander=0.45f; break;
        case BehaviourState::Evade:
            stSpd=1.28f; stSep=1.45f; stThreat=1.35f; stHome=0.62f; stWander=0.30f; break;
        case BehaviourState::Forage:
        default:
            stSpd=1.0f; stWander=0.95f; break;
        }

        float predFatSpd=isPred?fl(1.0f,0.68f,a.chaseFatigue):1.0f;
        float mSpd=mSpdBase*fl(0.70f,1.12f,actF)
                  *(isPred?fl(1.0f,1.55f,chase):fl(1.0f,1.28f,panic))*stSpd*predFatSpd;
        mSpd*=a.stateSpdMul;

        if(sN>0){
            Vec2 center=sPos/(float)sN;
            coh=vc(vn(center-a.pos)*mSpd-a.vel,sp.maxF);
            ali=vc(vn(sVel/(float)sN)*mSpd-a.vel,sp.maxF);}
        if(isPred&&npd2<1e29f)
            preyPur=vc(vn(npPos-a.pos)*mSpd-a.vel,sp.maxF)
                    *fl(0.65f,1.35f,a.hunger)*sp.chaseW*sp.calibrPred*huntReady*stPurs
                    *fc(npPref,0.55f,1.35f);
        Vec2 globalHunt(0,0);
        if(isPred&&npd2>1e29f){
            Vec2 center(0,0);float wsum=0.0f;
            for(const auto& b:agents){
                if(!b.alive)continue;
                const SpeciesInfo& bsp=species[b.spIdx];
                if(!canPredate(sp,bsp))continue;
                float pref=preyPreferenceWeight(sp,bsp)*preyMassFit(sp,bsp);
                if(pref<0.08f)continue;
                float w=(float)std::max(1,b.units)*fc(pref,0.20f,1.25f);
                center+=b.pos*w;wsum+=w;
            }
            if(wsum>1e-5f){
                center=center/wsum;
                globalHunt=vc(vn(center-a.pos)*mSpd-a.vel,sp.maxF)
                          *fl(0.35f,1.0f,a.hunger)*sp.chaseW*sp.calibrPred*huntReady*stPurs;
            }
        }

        // wander (Craig Reynolds circle method)
        a.wandAng+=(isPred?1.2f:1.8f)*a.stateTurnMul*dt+rndF(rng)*1.8f*a.stateTurnMul*dt;
        Vec2 fwd=spd>1e-7f?vn(a.vel):Vec2(cosf(a.wandAng),sinf(a.wandAng));
        Vec2 wctr=a.pos+fwd*0.04f;
        Vec2 wTarget=wctr+Vec2(cosf(a.wandAng),sinf(a.wandAng))*0.015f;
        float wScale=isPred?fl(0.45f,0.08f,chase):fl(0.62f,0.03f,panic);
        Vec2 wander=vn(wTarget-a.pos)*mSpd*wScale;
        Vec2 drift(cosf(a.wandAng*1.7f+a.pos.y*18.0f),sinf(a.wandAng*1.3f-a.pos.x*16.0f));
        wander+=drift*(sp.maxF*(isPred?0.9f:0.45f));

        // obstacle / water avoidance
        Vec2 obstAv(0,0);
        {float look=std::max(0.02f,mSpd*0.6f/sp.maxSpd*0.05f);
         Vec2 ahead(fc(a.pos.x+fwd.x*look,0,1),fc(a.pos.y+fwd.y*look,0,1));
         Cell ta=grid.sample(ahead);
         bool hardW=(ta.mask&tkB(TK::Water))!=0;
         float waterBarrier=fc(1.0f-sp.waterCross,0.0f,1.0f);
         float avW=waterBarrier*sp.hazardW*fl(1.0f,0.25f,sp.glide);
         float av=hardW?avW*fl(1.0f,1.8f,ta.water):avW*ta.water*0.55f;
         float rdP=sp.humanAvoid*ta.human*0.45f*sp.hazardW*fl(1.0f,0.25f,sp.glide);
         float slopeP=sp.slopeCost*ta.slope*0.25f*sp.hazardW*(isAerial?0.25f:1.0f);
         if(av>0.08f||rdP>0.08f){
             Vec2 side(-fwd.y,fwd.x);
             Cell sL=grid.sample(Vec2(fc(a.pos.x+side.x*look,0,1),fc(a.pos.y+side.y*look,0,1)));
             Cell sR=grid.sample(Vec2(fc(a.pos.x-side.x*look,0,1),fc(a.pos.y-side.y*look,0,1)));
             float leftCost=sL.risk+sL.water+0.80f*sL.human+0.35f*sL.slope;
             float rightCost=sR.risk+sR.water+0.80f*sR.human+0.35f*sR.slope;
             Vec2 best=leftCost<rightCost?side:side*(-1);
             obstAv=best*(av+rdP+slopeP)*sp.maxF*10*fl(1.0f,0.40f,sp.glide);}}

        // cover seeking (prey only)
        Vec2 coverF(0,0);
        if(!isPred){
            float need=fc(std::max(threat*sp.hazardW,(1-a.stamina)*0.4f),0,1);
            if(need>0.12f){
                Vec2 dir=sampleISSFDir(grid,a.pos,a.vel,0.05f,rng,[&](const Cell& c,float persist){
                    float road=(c.mask&tkB(TK::Road))?1.0f:0.0f;
                    return sp.betaCover*c.cover+0.15f*sp.betaFood*c.food
                         - sp.betaRisk*c.risk-0.65f*sp.betaWater*c.water
                         - 0.85f*sp.betaRoad*road-0.62f*sp.humanAvoid*c.human
                         - 0.28f*sp.slopeCost*c.slope+0.55f*sp.betaPersist*persist;
                });
                coverF=dir*sp.maxF*8*need;}}

        // food seeking
        Vec2 foodF(0,0);
        if(!isPred){
            if(a.hunger>0.18f){
                Vec2 dir=sampleISSFDir(grid,a.pos,a.vel,0.06f,rng,[&](const Cell& c,float persist){
                    float road=(c.mask&tkB(TK::Road))?1.0f:0.0f;
                    return sp.betaFood*c.food+0.22f*sp.betaCover*c.cover
                         - 0.95f*sp.betaRisk*c.risk-0.72f*sp.betaWater*c.water
                         - 0.60f*sp.betaRoad*road-0.50f*sp.humanAvoid*c.human
                         - 0.20f*sp.slopeCost*c.slope+0.70f*sp.betaPersist*persist;
                });
                foodF=dir*sp.maxF*6*a.hunger;}
            a.hunger=fc(a.hunger-dt*0.15f*tc.food,0,1);
        }else if(npd2>1e29f){
            Vec2 dir=sampleISSFDir(grid,a.pos,a.vel,0.07f,rng,[&](const Cell& c,float persist){
                float road=(c.mask&tkB(TK::Road))?1.0f:0.0f;
                return 0.18f*c.cover+0.08f*c.food-0.35f*c.risk-0.25f*road
                     - 0.35f*sp.humanAvoid*c.human-0.18f*sp.slopeCost*c.slope+0.58f*persist;
            });
            foodF=dir*sp.maxF*2;}

        Vec2 memoryF(0,0);
        if(!isPred){
            if(a.hunger>0.34f&&a.memFoodQ>0.08f){
                Vec2 to=a.memFoodPos-a.pos;
                if(vl2(to)>1e-8f)memoryF+=vc(vn(to)*mSpd-a.vel,sp.maxF)
                                   *sp.memoryW*a.memFoodQ*fl(0.55f,1.20f,a.hunger);
            }
            if((panic>0.22f||a.energy<0.30f)&&a.memSafeQ>0.08f){
                Vec2 to=a.memSafePos-a.pos;
                if(vl2(to)>1e-8f)memoryF+=vc(vn(to)*mSpd-a.vel,sp.maxF)
                                   *sp.memoryW*a.memSafeQ*fl(0.40f,1.10f,panic+0.35f*(1-a.energy));
            }
        }else if(npd2>1e29f&&a.memPreyQ>0.08f){
            Vec2 to=a.memPreyPos-a.pos;
            if(vl2(to)>1e-8f)memoryF+=vc(vn(to)*mSpd-a.vel,sp.maxF)
                               *sp.memoryW*a.memPreyQ*fl(0.30f,0.95f,a.hunger);
        }

        // territory / home range
        Vec2 terrF(0,0);
        {Vec2 toH=a.home-a.pos;float d=vl(toH);
         float ov=fc((d-a.terrR)/(a.terrR+1e-6f),0,1);
         float terrW=(isPred?fl(0.12f,0.48f,1-a.hunger):1.0f)*sp.homeW*sp.calibrHome*stHome;
         if(ov>0)terrF=vc(vn(toH)*mSpd-a.vel,sp.maxF)*ov*terrW;}

        // subtle orbital flow keeps groups from looking overly linear
        Vec2 orbitF(0,0);
        {
            Vec2 toH=a.home-a.pos;
            float d=vl(toH);
            if(d>1e-6f&&d<a.terrR*0.95f){
                Vec2 tang(-toH.y,toH.x);
                orbitF=vn(tang)*sp.maxF*(isPred?0.25f:fl(0.35f,0.15f,panic));
                orbitF*=fl(1.0f,0.35f,sp.glide)*stWander;
            }
        }

        // combine steering
        Vec2 acc(0,0);
        float cohW=(isPred?0.35f:fl(0.62f,0.24f,panic))*sp.cohW*sp.socialCoh*stCoh;
        float aliW=(isPred?0.55f:fl(0.45f,1.35f,panic))*sp.aliW*sp.socialAli*stAli;
        float sepW=(isPred?1.15f:fl(1.30f,2.25f,panic))*sp.sepW*sp.socialSep*stSep;
        float threatW=fl(2.4f,3.3f,panic)*sp.hazardW*stThreat;
        float pursuitW=(isPred?fl(0.9f,1.8f,chase):0.f)*sp.chaseW
                       *(isPred?fl(1.0f,0.62f,a.chaseFatigue)*fl(0.35f,1.0f,budgetNorm):1.0f);
        float wanderW=(isPred?fl(0.9f,0.35f,chase):fl(1.0f,0.30f,panic))*sp.wanderW*stWander;

        acc+=coh*cohW;
        acc+=ali*aliW;
        acc+=vc(sep,sp.maxF)*sepW;
        acc+=vc(threatAv,sp.maxF)*threatW;
        acc+=preyPur*pursuitW;
        acc+=globalHunt;
        acc+=obstAv;
        acc+=coverF;
        acc+=foodF;
        acc+=memoryF;
        acc+=terrF;
        acc+=orbitF;
        acc+=vc(wander,sp.maxF)*wanderW;
        acc=vc(acc,sp.maxF*12*ageForceMul);

        float baseDrag=isPred?fl(0.90f,0.96f,chase):fl(0.90f,0.83f,panic);
        float drag=fl(baseDrag,std::max(baseDrag,0.985f),sp.glide);
        a.vel+=acc*dt; a.vel*=drag;
        float v=vl(a.vel);
        if(v>mSpd)a.vel=vn(a.vel)*mSpd;
        float minCruiseBase=isPred?fl(0.05f,0.14f,chase):fl(0.04f,0.12f,panic);
        float minCruise=fl(minCruiseBase,std::max(minCruiseBase,0.18f),sp.glide);
        if(v<mSpd*minCruise&&v>1e-9f)a.vel=vn(a.vel)*(mSpd*minCruise);
        else if(v<1e-9f)a.vel=Vec2(cosf(a.wandAng)*mSpd*minCruise,sinf(a.wandAng)*mSpd*minCruise);

        // Body/state-specific turn-rate cap approximates realistic angular velocity limits.
        Vec2 oldDir=vl2(oldVel)>1e-12f?vn(oldVel):Vec2(cosf(a.wandAng),sinf(a.wandAng));
        float newSpd=vl(a.vel);
        if(newSpd>1e-8f){
            float oldAng=atan2f(oldDir.y,oldDir.x);
            float newAng=atan2f(a.vel.y,a.vel.x);
            float dAng=wrapPi(newAng-oldAng);
            float turnDyn=sp.maxTurnRate*fl(0.85f,1.35f,isPred?chase:panic)*a.stateTurnMul;
            float maxTurn=fc(turnDyn*dt,0.02f,1.2f);
            float applied=fc(dAng,-maxTurn,maxTurn);
            if(fabsf(dAng)>fabsf(applied)+1e-6f){
                float limAng=oldAng+applied;
                a.vel=Vec2(cosf(limAng)*newSpd,sinf(limAng)*newSpd);
            }
            metrics.turnDegSum+=fabsf(applied)*57.29578f;
            metrics.turnSamples+=1.0;
        }

        a.pos+=a.vel*dt;
        Cell post=grid.sample(a.pos);
        if(!isAerial&&(post.mask&tkB(TK::Water))!=0){
            float crossP=fc(sp.waterCross*fl(1.0f,0.58f,post.water),0.0f,1.0f);
            if(rnd01(rng)>crossP){
                a.pos-=a.vel*dt*1.35f;
                a.vel*=0.35f;
                a.wandAng+=rndF(rng)*0.6f;
                a.stamina=fc(a.stamina-dt*0.04f,0,1);
            }else{
                a.stamina=fc(a.stamina-dt*0.16f*(1.0f-sp.waterCross),0,1);
            }
        }
        bounce(a.pos.x,a.vel.x,0.005f,0.995f);
        bounce(a.pos.y,a.vel.y,0.005f,0.995f);
        float w=(float)std::max(1,a.units);
        homeDistAccum[a.spIdx]+=vl(a.pos-a.home)*w;
        homeDistSamples[a.spIdx]+=w;
        metrics.speedNormSum+=fc(vl(a.vel)/(sp.maxSpd+1e-6f),0.0f,2.0f);
        metrics.speedSamples+=1.0;
    }

    // predator captures
    for(int i=0;i<(int)agents.size();i++){
        Agent& pred=agents[i];
        if(!pred.alive||species[pred.spIdx].role!=Role::Predator)continue;
        if(pred.killCd>0||pred.attackCd>0||pred.hunger<0.40f||pred.energy<0.12f)continue;
        const SpeciesInfo& psp=species[pred.spIdx];
        float budgetN=fc(pred.killBudget/(0.25f+psp.killBudgetPerDay*0.55f),0.0f,1.0f);
        if(budgetN<0.05f)continue;
        float cR2=std::max(0.000016f,
            psp.maxSpd*psp.maxSpd*0.00095f*psp.chaseW*fl(1.0f,1.45f,psp.glide));
        int vic=-1;float bd=1e30f;
        float preyLocal=0.0f;
        sh.forN(pred.pos,psp.glide>0.5f?3:2,[&](int j){
            if(j==i)return;Agent& prey=agents[j];
            if(!prey.alive)return;
            const SpeciesInfo& preySp=species[prey.spIdx];
            if(!canPredate(psp,preySp))return;
            float d2=vl2(prey.pos-pred.pos);
            float d=sqrtf(d2);
            float groupFac=fl(1.0f,2.0f,fc(log2f((float)std::max(1,prey.units)+1.0f)/4.0f,0.0f,1.0f));
            float pref=preyPreferenceWeight(psp,preySp)*preyMassFit(psp,preySp);
            if(pref<0.08f)return;
            float scanR=psp.vis*1.35f;
            if(d<scanR){
                float nearF=1.0f-fc(d/(scanR+1e-6f),0.0f,1.0f);
                preyLocal+=fl(0.20f,1.10f,nearF)*fl(1.0f,1.8f,fc(log2f((float)std::max(1,prey.units)+1.0f)/4.0f,0.0f,1.0f));
            }
            float motion=fc(vl(prey.vel)/(preySp.maxSpd+1e-6f),0.0f,1.6f);
            float pDet=expf(-2.0f*d/(psp.vis+1e-6f))*psp.detectScale*fl(0.86f,1.16f,motion);
            pDet=fc(pDet,0.0f,1.0f);
            metrics.detectAttempts+=1.0;
            metrics.detectHits+=pDet;
            if(pDet<0.05f||rnd01(rng)>pDet)return;
            float eff=d2/(groupFac*fc(pref*pDet,0.18f,1.35f));
            if(d2<cR2&&eff<bd){bd=eff;vic=j;}});
        if(vic>=0){
            const SpeciesInfo& preySp=species[agents[vic].spIdx];
            float pKill=psp.body==BodyType::Aerial?0.09f:
                        psp.body==BodyType::Mammal?0.15f:0.07f;
            pKill*=psp.baseKillProb>1e-5f?psp.baseKillProb/0.18f:1.0f;
            pKill*=psp.calibrPred;
            pKill*=fl(0.28f,1.0f,budgetN);
            pKill*=fl(1.0f,0.62f,pred.chaseFatigue);
            float pref=preyPreferenceWeight(psp,preySp)*preyMassFit(psp,preySp);
            pKill*=fc(pref,0.35f,1.35f);
            pKill*=fl(0.70f,1.25f,pred.hunger);
            pKill*=fl(0.65f,1.15f,pred.stamina);
            pKill*=fl(0.70f,1.10f,pred.energy);
            // Holling-II style saturation: low local prey density suppresses kill events.
            float q=psp.body==BodyType::Aerial?0.55f:psp.body==BodyType::Mammal?0.44f:0.34f;
            float h=psp.body==BodyType::Aerial?0.70f:1.05f;
            float holling=(q*preyLocal)/(1.0f+q*h*preyLocal);
            pKill*=fl(0.45f,1.0f,fc(holling,0.0f,1.0f));
            pKill=fc(pKill,0.015f,0.32f);
            metrics.predAttempts+=1.0;
            if(rnd01(rng)<pKill){
                Agent& prey=agents[vic];
                if(prey.units>1)prey.units--;
                else prey.alive=false;
                float satiation=fl(0.18f,0.36f,fc(preySp.bodyMassKg/(psp.bodyMassKg+1e-6f),0.0f,1.0f));
                pred.hunger=fc(pred.hunger-satiation,0,1);
                pred.energy=fc(pred.energy+0.25f+satiation*0.30f,0,1);
                pred.stamina=fc(pred.stamina+0.16f,0,1);
                float killCost=fl(0.72f,1.30f,fc(preySp.bodyMassKg/(psp.bodyMassKg+1e-6f),0.0f,1.0f));
                pred.killBudget=std::max(0.0f,pred.killBudget-killCost);
                pred.attackCd=psp.attackIntervalSec*fl(0.95f,1.55f,rnd01(rng));
                pred.killCd=psp.killIntervalSec*fl(0.78f,1.28f,rnd01(rng));
                pred.chaseFatigue=fc(pred.chaseFatigue+0.06f,0.0f,1.0f);
                predKills[pred.spIdx]++;
                metrics.predKills+=1.0;
            }else{
                pred.stamina=fc(pred.stamina-0.08f,0,1);
                pred.energy=fc(pred.energy-0.045f,0,1);
                pred.attackCd=std::max(pred.attackCd,psp.attackIntervalSec*fl(0.65f,1.25f,rnd01(rng)));
                pred.chaseFatigue=fc(pred.chaseFatigue+0.11f,0.0f,1.0f);
            }
        }
    }
}

struct DemographyDelta{
    int births=0;
    int deaths=0;
    int expiredAgents=0;
};

static int stochasticCount(float expected,std::mt19937& rng){
    if(!(expected>0.0f))return 0;
    int whole=(int)floorf(expected);
    float frac=expected-(float)whole;
    std::uniform_real_distribution<float>u(0.0f,1.0f);
    if(u(rng)<frac)whole++;
    return std::max(0,whole);
}

static DemographyDelta applyPopulationDynamics(std::vector<Agent>& agents,
    const std::vector<SpeciesInfo>& species,std::mt19937& rng,float dtSec){
    DemographyDelta out;
    if(dtSec<=0.0f||species.empty()||agents.empty())return out;
    float dtDays=dtSec/86400.0f;
    std::vector<int>pop(species.size(),0);
    for(const auto& a:agents){
        if(!a.alive)continue;
        pop[(size_t)a.spIdx]+=std::max(1,a.units);
    }
    for(auto& a:agents){
        if(!a.alive)continue;
        const SpeciesInfo& sp=species[(size_t)a.spIdx];
        float lifeDays=std::max(120.0f,sp.lifespanDays);
        a.ageNorm=fc(a.ageNorm+dtDays/lifeDays,0.0f,1.8f);
        if(a.reproCd>0.0f)a.reproCd=std::max(0.0f,a.reproCd-dtSec);

        float matN=fc(sp.maturityDays/lifeDays,0.05f,0.65f);
        float adultN=fc((a.ageNorm-matN)/std::max(0.05f,1.0f-matN),0.0f,1.0f);
        float seniorN=fc((a.ageNorm-0.78f)/0.22f,0.0f,1.0f);
        float cond=fc(0.45f*a.energy+0.35f*a.stamina+0.20f*(1.0f-a.hunger),0.0f,1.0f);

        float crowd=0.0f;
        if(sp.carryingCap>0){
            crowd=fc((float)pop[(size_t)a.spIdx]/(float)sp.carryingCap,0.0f,3.0f);
        }
        float mortRate=sp.mortalityPerDay;
        mortRate*=fl(0.75f,2.0f,1.0f-cond);
        mortRate*=fl(0.9f,2.6f,seniorN);
        if(crowd>1.0f)mortRate*=fl(1.0f,2.4f,fc((crowd-1.0f)/1.2f,0.0f,1.0f));
        if(a.ageNorm>1.0f)mortRate+=0.06f*(a.ageNorm-1.0f);

        int units=std::max(1,a.units);
        int deaths=stochasticCount(units*mortRate*dtDays,rng);
        if(deaths>0){
            deaths=std::min(deaths,a.units);
            a.units-=deaths;
            pop[(size_t)a.spIdx]-=deaths;
            out.deaths+=deaths;
        }
        if(a.units<=0||a.ageNorm>=1.35f){
            if(a.units>0)out.deaths+=a.units;
            a.alive=false;
            a.units=0;
            out.expiredAgents++;
            continue;
        }

        bool canBreed=adultN>0.40f&&a.ageNorm<0.92f&&a.reproCd<=0.0f&&a.energy>0.45f&&a.hunger<0.62f;
        if(!canBreed)continue;
        float densityFac=1.0f;
        if(sp.carryingCap>0)densityFac=fc(1.0f-(float)pop[(size_t)a.spIdx]/(float)sp.carryingCap,0.0f,1.0f);
        if(densityFac<=0.01f){
            a.reproCd=fl(1800.0f,7200.0f,1.0f-cond);
            continue;
        }
        float reproCond=adultN*cond*densityFac;
        float birthsExpected=(float)a.units*sp.fecundityPerDay*dtDays*reproCond;
        int births=stochasticCount(birthsExpected,rng);
        if(births>0){
            a.units+=births;
            pop[(size_t)a.spIdx]+=births;
            out.births+=births;
            a.energy=fc(a.energy-0.08f-0.04f*reproCond,0.0f,1.0f);
            a.hunger=fc(a.hunger+0.06f+0.05f*reproCond,0.0f,1.0f);
            a.reproCd=fl(2400.0f,9600.0f,1.0f-cond);
            a.ageNorm=std::max(a.ageNorm,matN+0.02f);
        }else{
            a.reproCd=fl(1400.0f,5200.0f,1.0f-cond);
        }
    }
    return out;
}

// ============================================================
// OpenGL helpers
// ============================================================
static GLuint mkShader(GLenum t,const char* src){
    GLuint s=glCreateShader(t);glShaderSource(s,1,&src,nullptr);glCompileShader(s);
    GLint ok;glGetShaderiv(s,GL_COMPILE_STATUS,&ok);
    if(!ok){GLint l;glGetShaderiv(s,GL_INFO_LOG_LENGTH,&l);
            std::string lg(l,'\0');glGetShaderInfoLog(s,l,nullptr,lg.data());logE("sh:"+lg);}
    return s;}
static GLuint mkProg(const char* vs,const char* fs){
    GLuint v=mkShader(GL_VERTEX_SHADER,vs),f=mkShader(GL_FRAGMENT_SHADER,fs);
    GLuint p=glCreateProgram();glAttachShader(p,v);glAttachShader(p,f);glLinkProgram(p);
    glDeleteShader(v);glDeleteShader(f);return p;}

// ============================================================
// Tiny 5x7 bitmap font
// ============================================================
static const uint8_t kFont[][5]={
    {0x00,0x00,0x00,0x00,0x00},{0x00,0x00,0x5F,0x00,0x00},{0x00,0x07,0x00,0x07,0x00},
    {0x14,0x7F,0x14,0x7F,0x14},{0x24,0x2A,0x7F,0x2A,0x12},{0x23,0x13,0x08,0x64,0x62},
    {0x36,0x49,0x55,0x22,0x50},{0x00,0x05,0x03,0x00,0x00},{0x00,0x1C,0x22,0x41,0x00},
    {0x00,0x41,0x22,0x1C,0x00},{0x08,0x2A,0x1C,0x2A,0x08},{0x08,0x08,0x3E,0x08,0x08},
    {0x00,0x50,0x30,0x00,0x00},{0x08,0x08,0x08,0x08,0x08},{0x00,0x60,0x60,0x00,0x00},
    {0x20,0x10,0x08,0x04,0x02},{0x3E,0x51,0x49,0x45,0x3E},{0x00,0x42,0x7F,0x40,0x00},
    {0x42,0x61,0x51,0x49,0x46},{0x21,0x41,0x45,0x4B,0x31},{0x18,0x14,0x12,0x7F,0x10},
    {0x27,0x45,0x45,0x45,0x39},{0x3C,0x4A,0x49,0x49,0x30},{0x01,0x71,0x09,0x05,0x03},
    {0x36,0x49,0x49,0x49,0x36},{0x06,0x49,0x49,0x29,0x1E},{0x00,0x36,0x36,0x00,0x00},
    {0x00,0x56,0x36,0x00,0x00},{0x08,0x14,0x22,0x41,0x00},{0x14,0x14,0x14,0x14,0x14},
    {0x00,0x41,0x22,0x14,0x08},{0x02,0x01,0x51,0x09,0x06},{0x32,0x49,0x79,0x41,0x3E},
    {0x7E,0x11,0x11,0x11,0x7E},{0x7F,0x49,0x49,0x49,0x36},{0x3E,0x41,0x41,0x41,0x22},
    {0x7F,0x41,0x41,0x22,0x1C},{0x7F,0x49,0x49,0x49,0x41},{0x7F,0x09,0x09,0x09,0x01},
    {0x3E,0x41,0x49,0x49,0x7A},{0x7F,0x08,0x08,0x08,0x7F},{0x00,0x41,0x7F,0x41,0x00},
    {0x20,0x40,0x41,0x3F,0x01},{0x7F,0x08,0x14,0x22,0x41},{0x7F,0x40,0x40,0x40,0x40},
    {0x7F,0x02,0x0C,0x02,0x7F},{0x7F,0x04,0x08,0x10,0x7F},{0x3E,0x41,0x41,0x41,0x3E},
    {0x7F,0x09,0x09,0x09,0x06},{0x3E,0x41,0x51,0x21,0x5E},{0x7F,0x09,0x19,0x29,0x46},
    {0x46,0x49,0x49,0x49,0x31},{0x01,0x01,0x7F,0x01,0x01},{0x3F,0x40,0x40,0x40,0x3F},
    {0x1F,0x20,0x40,0x20,0x1F},{0x3F,0x40,0x38,0x40,0x3F},{0x63,0x14,0x08,0x14,0x63},
    {0x07,0x08,0x70,0x08,0x07},{0x61,0x51,0x49,0x45,0x43},{0x00,0x7F,0x41,0x41,0x00},
    {0x02,0x04,0x08,0x10,0x20},{0x00,0x41,0x41,0x7F,0x00},{0x04,0x02,0x01,0x02,0x04},
    {0x40,0x40,0x40,0x40,0x40},{0x00,0x01,0x02,0x04,0x00},{0x20,0x54,0x54,0x54,0x78},
    {0x7F,0x48,0x44,0x44,0x38},{0x38,0x44,0x44,0x44,0x20},{0x38,0x44,0x44,0x48,0x7F},
    {0x38,0x54,0x54,0x54,0x18},{0x08,0x7E,0x09,0x01,0x02},{0x0C,0x52,0x52,0x52,0x3E},
    {0x7F,0x08,0x04,0x04,0x78},{0x00,0x44,0x7D,0x40,0x00},{0x20,0x40,0x44,0x3D,0x00},
    {0x7F,0x10,0x28,0x44,0x00},{0x00,0x41,0x7F,0x40,0x00},{0x7C,0x04,0x18,0x04,0x78},
    {0x7C,0x08,0x04,0x04,0x78},{0x38,0x44,0x44,0x44,0x38},{0x7C,0x14,0x14,0x14,0x08},
    {0x08,0x14,0x14,0x18,0x7C},{0x7C,0x08,0x04,0x04,0x08},{0x48,0x54,0x54,0x54,0x20},
    {0x04,0x3F,0x44,0x40,0x20},{0x3C,0x40,0x40,0x20,0x7C},{0x1C,0x20,0x40,0x20,0x1C},
    {0x3C,0x40,0x30,0x40,0x3C},{0x44,0x28,0x10,0x28,0x44},{0x0C,0x50,0x50,0x50,0x3C},
    {0x44,0x64,0x54,0x4C,0x44}};

struct TextRenderer{
    GLuint vao=0,vbo=0,prog=0;
    std::vector<float>verts;
    float scaleMul=1.0f;
    void init(){
        const char* vs=R"(#version 330 core
layout(location=0)in vec2 aPos;layout(location=1)in vec3 aCol;
out vec3 vCol;
void main(){vCol=aCol;gl_Position=vec4(aPos,0,1);gl_PointSize=2.0;})";
        const char* fs=R"(#version 330 core
in vec3 vCol;out vec4 FragColor;
void main(){FragColor=vec4(vCol,1.0);})";
        prog=mkProg(vs,fs);
        glGenVertexArrays(1,&vao);glGenBuffers(1,&vbo);
        glBindVertexArray(vao);glBindBuffer(GL_ARRAY_BUFFER,vbo);
        glBufferData(GL_ARRAY_BUFFER,1<<21,nullptr,GL_STREAM_DRAW);
        glVertexAttribPointer(0,2,GL_FLOAT,GL_FALSE,20,(void*)0);glEnableVertexAttribArray(0);
        glVertexAttribPointer(1,3,GL_FLOAT,GL_FALSE,20,(void*)8);glEnableVertexAttribArray(1);
        glBindVertexArray(0);}
    void setScale(float s){scaleMul=fc(s,0.5f,3.0f);}
    void clear(){verts.clear();}
    void addChar(char ch,float px,float py,float sw,float sh,
                 float r=1,float g=1,float b=1,float sc=1){
        int idx=(unsigned char)ch-32;
        if(idx<0||idx>=(int)(sizeof(kFont)/5))return;
        for(int col=0;col<5;col++){
            uint8_t bits=kFont[idx][col];
            for(int row=0;row<7;row++){
                if(!(bits&(1<<row)))continue;
                for(int sy=0;sy<(int)sc;sy++)for(int sx=0;sx<(int)sc;sx++){
                    float fx=px+col*sc+sx,fy=py+row*sc+sy;
                    verts.push_back(fx/sw*2-1);verts.push_back(1-fy/sh*2);
                    verts.push_back(r);verts.push_back(g);verts.push_back(b);}}}}
    void addStr(const std::string& s,float px,float py,float sw,float sh,
                float r=1,float g=1,float b=1,float sc=1){
        float ssc=std::max(0.5f,sc*scaleMul);
        for(char c:s){addChar(c,px,py,sw,sh,r,g,b,ssc);px+=(5+1)*ssc;}}
    void draw(){
        if(verts.empty())return;
        glBindBuffer(GL_ARRAY_BUFFER,vbo);
        glBufferSubData(GL_ARRAY_BUFFER,0,(GLsizeiptr)(verts.size()*4),verts.data());
        glBindBuffer(GL_ARRAY_BUFFER,0);
        glUseProgram(prog);glBindVertexArray(vao);
        glEnable(GL_PROGRAM_POINT_SIZE);
        glDrawArrays(GL_POINTS,0,(GLsizei)(verts.size()/5));
        glBindVertexArray(0);}};

struct RectRenderer{
    GLuint vao=0,vbo=0,prog=0;
    std::vector<float>verts;
    void init(){
        const char* vs=R"(#version 330 core
layout(location=0)in vec2 aPos;layout(location=1)in vec4 aCol;
out vec4 vCol;
void main(){vCol=aCol;gl_Position=vec4(aPos,0,1);})";
        const char* fs=R"(#version 330 core
in vec4 vCol;out vec4 FragColor;
void main(){FragColor=vCol;})";
        prog=mkProg(vs,fs);
        glGenVertexArrays(1,&vao);glGenBuffers(1,&vbo);
        glBindVertexArray(vao);glBindBuffer(GL_ARRAY_BUFFER,vbo);
        glBufferData(GL_ARRAY_BUFFER,1<<20,nullptr,GL_STREAM_DRAW);
        glVertexAttribPointer(0,2,GL_FLOAT,GL_FALSE,24,(void*)0);glEnableVertexAttribArray(0);
        glVertexAttribPointer(1,4,GL_FLOAT,GL_FALSE,24,(void*)8);glEnableVertexAttribArray(1);
        glBindVertexArray(0);}
    void clear(){verts.clear();}
    void addRect(float x0,float y0,float x1,float y1,float sw,float sh,
                 float r,float g,float b,float a=0.85f){
        auto nx=[&](float x){return x/sw*2-1;};
        auto ny=[&](float y){return 1-y/sh*2;};
        float pts[6][6]={
            {nx(x0),ny(y0),r,g,b,a},{nx(x1),ny(y0),r,g,b,a},{nx(x1),ny(y1),r,g,b,a},
            {nx(x0),ny(y0),r,g,b,a},{nx(x1),ny(y1),r,g,b,a},{nx(x0),ny(y1),r,g,b,a}};
        for(auto& v:pts)for(float f:v)verts.push_back(f);}
    void draw(){
        if(verts.empty())return;
        glBindBuffer(GL_ARRAY_BUFFER,vbo);
        glBufferSubData(GL_ARRAY_BUFFER,0,(GLsizeiptr)(verts.size()*4),verts.data());
        glBindBuffer(GL_ARRAY_BUFFER,0);
        glUseProgram(prog);glBindVertexArray(vao);
        glDrawArrays(GL_TRIANGLES,0,(GLsizei)(verts.size()/6));
        glBindVertexArray(0);}};

// ============================================================
// Startup config (interactive location selector + CLI prefills)
// ============================================================
struct LaunchResult{
    bool launched=false;
    bool compareRequested=false;
    std::string place;
    std::vector<SpeciesInfo> species;
    BBox bbox;
    LatLon center;
    float timeScale=40.0f;};

struct CliOptions{
    std::string place="Central Park, New York";
    float halfDeg=0.05f;
    float timeScale=40.0f;
    std::string exportCsvPath;
    float exportIntervalSec=1.0f;
    bool exportAgents=false;
    float maxSimSeconds=0.0f;
    bool hasSeed=false;
    uint32_t seed=0;
    bool strictLive=false;
    bool offline=false;
    bool showHelp=false;
};

static bool parseFloat(const char* s,float& out){
    if(!s)return false;
    char* end=nullptr;
    float v=strtof(s,&end);
    if(end==s||*end!='\0'||!std::isfinite(v))return false;
    out=v;
    return true;
}

static bool parseUInt32(const char* s,uint32_t& out){
    if(!s)return false;
    char* end=nullptr;
    unsigned long long v=strtoull(s,&end,10);
    if(end==s||*end!='\0'||v>std::numeric_limits<uint32_t>::max())return false;
    out=(uint32_t)v;
    return true;
}

static CliOptions parseCli(int argc,char** argv){
    CliOptions o;
    for(int i=1;i<argc;i++){
        std::string a=argv[i];
        if(a=="-h"||a=="--help"){o.showHelp=true;continue;}
        if(a=="--place"&&i+1<argc){o.place=argv[++i];continue;}
        if((a=="--halfdeg"||a=="--radius")&&i+1<argc){
            float v=0;
            if(parseFloat(argv[++i],v))o.halfDeg=fc(v,0.01f,0.5f);
            else logW("Invalid --halfdeg value; using default.");
            continue;
        }
        if((a=="--speed"||a=="--timescale")&&i+1<argc){
            float v=0;
            if(parseFloat(argv[++i],v))o.timeScale=fc(v,1.f,500.f);
            else logW("Invalid --speed value; using default.");
            continue;
        }
        if(a=="--export-csv"&&i+1<argc){o.exportCsvPath=argv[++i];continue;}
        if(a=="--export-interval"&&i+1<argc){
            float v=0;
            if(parseFloat(argv[++i],v))o.exportIntervalSec=fc(v,0.1f,600.0f);
            else logW("Invalid --export-interval value; using default.");
            continue;
        }
        if(a=="--export-agents"){o.exportAgents=true;continue;}
        if(a=="--max-sim-seconds"&&i+1<argc){
            float v=0;
            if(parseFloat(argv[++i],v))o.maxSimSeconds=std::max(0.0f,v);
            else logW("Invalid --max-sim-seconds value; ignoring.");
            continue;
        }
        if(a=="--seed"&&i+1<argc){
            uint32_t v=0;
            if(parseUInt32(argv[++i],v)){o.seed=v;o.hasSeed=true;}
            else logW("Invalid --seed value; ignoring.");
            continue;
        }
        if(a=="--strict-live"){o.strictLive=true;continue;}
        if(a=="--offline"){o.offline=true;continue;}
        if(a=="--online"){o.offline=false;continue;}
        logW("Unknown argument: "+a);
    }
    return o;
}

static void printUsage(const char* exe){
    std::cerr
        <<"Usage: "<<(exe?exe:"biodiversity_boids")<<" [options]\n"
        <<"  --place \"Name\"     Prefill startup GUI location query (default: Central Park, New York)\n"
        <<"  --halfdeg 0.05       Prefill half-size bbox in degrees (0.01..0.5)\n"
        <<"  --speed 40           Prefill initial simulation speed (1..500)\n"
        <<"  --seed N             Deterministic RNG seed for reproducible runs\n"
        <<"  --max-sim-seconds N  Auto-exit after N simulated seconds (0 disables)\n"
        <<"  --export-csv PATH    Write telemetry CSV (global + per-species + deltas)\n"
        <<"  --export-interval S  CSV sample interval in simulated seconds (0.1..600)\n"
        <<"  --export-agents      Add per-agent rows (bigger files, more detail)\n"
        <<"  --strict-live        Disable built-in species fallback\n"
        <<"  --offline            Disable live API requests and use cache/local presets only\n"
        <<"  --online             Re-enable live API requests (overrides --offline)\n"
        <<"  -h, --help           Show help\n";
}

static std::optional<std::string> runCaptureCommand(const std::string& cmd){
#ifdef _WIN32
    FILE* pipe=_popen(cmd.c_str(),"r");
#else
    FILE* pipe=popen(cmd.c_str(),"r");
#endif
    if(!pipe)return std::nullopt;
    std::string out;
    char buf[512];
    while(fgets(buf,sizeof(buf),pipe))out+=buf;
#ifdef _WIN32
    _pclose(pipe);
#else
    pclose(pipe);
#endif
    out=trimCopy(out);
    if(out.empty())return std::nullopt;
    return out;
}

static std::string defaultExportPath(const std::string& prefix,const std::string& ext){
    std::ostringstream os;
    os<<"cache/exports/"<<prefix<<"_"<<std::time(nullptr)<<"."<<ext;
    return os.str();
}

static std::optional<std::string> promptCsvSavePath(){
#ifdef __APPLE__
    const std::string cmd=
        "osascript "
        "-e 'try' "
        "-e 'set f to choose file name with prompt \"Save CSV export as\" default name \"boids_export.csv\"' "
        "-e 'POSIX path of f' "
        "-e 'on error number -128' "
        "-e 'return \"\"' "
        "-e 'end try'";
    if(auto out=runCaptureCommand(cmd))return out;
#elif defined(_WIN32)
    const std::string cmd=
        "powershell -NoProfile -Command "
        "\"Add-Type -AssemblyName System.Windows.Forms; "
        "$d=New-Object System.Windows.Forms.SaveFileDialog; "
        "$d.FileName='boids_export.csv'; "
        "$d.Filter='CSV files (*.csv)|*.csv|All files (*.*)|*.*'; "
        "if($d.ShowDialog() -eq 'OK'){Write-Output $d.FileName}\"";
    if(auto out=runCaptureCommand(cmd))return out;
#else
    if(auto out=runCaptureCommand(
            "zenity --file-selection --save --confirm-overwrite "
            "--title=\"Save CSV export as\" --filename=\"boids_export.csv\" 2>/dev/null"))
        return out;
    if(auto out=runCaptureCommand(
            "kdialog --getsavefilename \"$HOME/boids_export.csv\" \"*.csv\" 2>/dev/null"))
        return out;
#endif
    return defaultExportPath("boids_export","csv");
}

static std::optional<std::string> promptPdfSavePath(){
#ifdef __APPLE__
    const std::string cmd=
        "osascript "
        "-e 'try' "
        "-e 'set f to choose file name with prompt \"Save PDF report as\" default name \"boids_report.pdf\"' "
        "-e 'POSIX path of f' "
        "-e 'on error number -128' "
        "-e 'return \"\"' "
        "-e 'end try'";
    if(auto out=runCaptureCommand(cmd))return out;
#elif defined(_WIN32)
    const std::string cmd=
        "powershell -NoProfile -Command "
        "\"Add-Type -AssemblyName System.Windows.Forms; "
        "$d=New-Object System.Windows.Forms.SaveFileDialog; "
        "$d.FileName='boids_report.pdf'; "
        "$d.Filter='PDF files (*.pdf)|*.pdf|All files (*.*)|*.*'; "
        "if($d.ShowDialog() -eq 'OK'){Write-Output $d.FileName}\"";
    if(auto out=runCaptureCommand(cmd))return out;
#else
    if(auto out=runCaptureCommand(
            "zenity --file-selection --save --confirm-overwrite "
            "--title=\"Save PDF report as\" --filename=\"boids_report.pdf\" 2>/dev/null"))
        return out;
    if(auto out=runCaptureCommand(
            "kdialog --getsavefilename \"$HOME/boids_report.pdf\" \"*.pdf\" 2>/dev/null"))
        return out;
#endif
    return defaultExportPath("boids_report","pdf");
}

static std::string pdfTextEscape(const std::string& s){
    std::string out;
    out.reserve(s.size()+8);
    for(char c:s){
        if(c=='\\'||c=='('||c==')')out.push_back('\\');
        if(c=='\n'||c=='\r')out.push_back(' ');
        else out.push_back(c);
    }
    return out;
}

static bool writePdfPage(const std::string& path,float pageW,float pageH,const std::string& stream){
    fs::path p(path);
    if(p.has_parent_path()){
        std::error_code ec;
        fs::create_directories(p.parent_path(),ec);
    }
    auto f2=[&](float v){
        std::ostringstream os;
        os<<std::fixed<<std::setprecision(2)<<v;
        return os.str();
    };
    std::string pdf="%PDF-1.4\n";
    std::array<size_t,6> off{};
    auto addObj=[&](int idx,const std::string& body){
        off[(size_t)idx]=pdf.size();
        pdf+=std::to_string(idx)+" 0 obj\n"+body+"\nendobj\n";
    };
    addObj(1,"<< /Type /Catalog /Pages 2 0 R >>");
    addObj(2,"<< /Type /Pages /Kids [3 0 R] /Count 1 >>");
    addObj(3,"<< /Type /Page /Parent 2 0 R /MediaBox [0 0 "+f2(pageW)+" "+f2(pageH)+"] "
             "/Contents 4 0 R /Resources << /Font << /F1 5 0 R >> >> >>");
    addObj(4,"<< /Length "+std::to_string(stream.size())+" >>\nstream\n"+stream+"endstream");
    addObj(5,"<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica >>");

    size_t xrefPos=pdf.size();
    pdf+="xref\n0 6\n";
    pdf+="0000000000 65535 f \n";
    for(int i=1;i<=5;i++){
        char b[32];
        std::snprintf(b,sizeof(b),"%010zu 00000 n \n",off[(size_t)i]);
        pdf+=b;
    }
    pdf+="trailer\n<< /Size 6 /Root 1 0 R >>\nstartxref\n"+std::to_string(xrefPos)+"\n%%EOF\n";

    std::ofstream out(path,std::ios::binary|std::ios::trunc);
    if(!out.good())return false;
    out.write(pdf.data(),(std::streamsize)pdf.size());
    return out.good();
}

struct PdfCanvas{
    float w=900.0f,h=620.0f;
    std::ostringstream ops;
    explicit PdfCanvas(float pageW,float pageH):w(pageW),h(pageH){}
    float yPdf(float yTop)const{return h-yTop;}
    void fillRect(float x,float yTop,float rw,float rh,float r,float g,float b){
        if(rw<=0.0f||rh<=0.0f)return;
        float y=yPdf(yTop+rh);
        ops<<std::fixed<<std::setprecision(3)
           <<r<<" "<<g<<" "<<b<<" rg "
           <<x<<" "<<y<<" "<<rw<<" "<<rh<<" re f\n";
    }
    void strokeRect(float x,float yTop,float rw,float rh,float lw,float r,float g,float b){
        if(rw<=0.0f||rh<=0.0f)return;
        float y=yPdf(yTop+rh);
        ops<<std::fixed<<std::setprecision(3)
           <<r<<" "<<g<<" "<<b<<" RG "<<lw<<" w "
           <<x<<" "<<y<<" "<<rw<<" "<<rh<<" re S\n";
    }
    void line(float x0,float y0Top,float x1,float y1Top,float lw,float r,float g,float b){
        ops<<std::fixed<<std::setprecision(3)
           <<r<<" "<<g<<" "<<b<<" RG "<<lw<<" w "
           <<x0<<" "<<yPdf(y0Top)<<" m "
           <<x1<<" "<<yPdf(y1Top)<<" l S\n";
    }
    void text(float x,float yTop,float size,const std::string& raw,float r=0.10f,float g=0.12f,float b=0.10f){
        std::string s=pdfTextEscape(asciiClip(raw,130));
        float y=yPdf(yTop+size);
        ops<<std::fixed<<std::setprecision(3)
           <<"BT /F1 "<<size<<" Tf "
           <<r<<" "<<g<<" "<<b<<" rg "
           <<x<<" "<<y<<" Td ("<<s<<") Tj ET\n";
    }
    std::string str()const{return ops.str();}
};

static float heatSampleBilerp(const std::vector<float>& heat,int n,float u,float v){
    if(n<=0||heat.empty())return 0.0f;
    u=fc(u,0.0f,1.0f);
    v=fc(v,0.0f,1.0f);
    float fx=u*(n-1),fy=v*(n-1);
    int x0=(int)fx,y0=(int)fy;
    int x1=std::min(n-1,x0+1),y1=std::min(n-1,y0+1);
    float tx=fx-x0,ty=fy-y0;
    auto at=[&](int x,int y){return heat[(size_t)y*n+(size_t)x];};
    float v00=at(x0,y0),v10=at(x1,y0),v01=at(x0,y1),v11=at(x1,y1);
    float a=fl(v00,v10,tx),b=fl(v01,v11,tx);
    return fl(a,b,ty);
}

static std::array<float,3> pdfHeatColor(float v){
    v=fc(v,0.0f,1.0f);
    float r=fl(0.06f,0.92f,powf(v,0.85f));
    float g=fl(0.14f,0.72f,powf(v,0.70f));
    float b=fl(0.20f,0.22f,powf(v,0.50f));
    return {r,g,b};
}

static void pdfDrawHeatmap(PdfCanvas& pdf,float x,float y,float box,
    const std::vector<float>& heat,int heatN){
    pdf.fillRect(x-1.5f,y-1.5f,box+3.0f,box+3.0f,0.10f,0.12f,0.10f);
    int drawN=std::max(8,std::min(40,heatN));
    float cs=box/(float)drawN;
    for(int r=0;r<drawN;r++)for(int c=0;c<drawN;c++){
        float u=((float)c+0.5f)/(float)drawN;
        float v=((float)r+0.5f)/(float)drawN;
        float hv=heatSampleBilerp(heat,heatN,u,v);
        auto col=pdfHeatColor(hv);
        pdf.fillRect(x+c*cs,y+r*cs,cs+0.2f,cs+0.2f,col[0],col[1],col[2]);
    }
    pdf.strokeRect(x,y,box,box,0.8f,0.24f,0.28f,0.24f);
}

static std::vector<float> buildAgentHeatSnapshot(const std::vector<Agent>& agents,int n){
    n=std::max(8,std::min(128,n));
    std::vector<float> heat((size_t)n*(size_t)n,0.0f);
    for(const auto& a:agents){
        if(!a.alive)continue;
        int units=std::max(1,a.units);
        float fx=fc(a.pos.x*(n-1),0.0f,(float)(n-1));
        float fy=fc((1.0f-a.pos.y)*(n-1),0.0f,(float)(n-1));
        int x0=(int)fx,y0=(int)fy;
        int x1=std::min(n-1,x0+1),y1=std::min(n-1,y0+1);
        float tx=fx-x0,ty=fy-y0;
        float w00=(1.0f-tx)*(1.0f-ty);
        float w10=tx*(1.0f-ty);
        float w01=(1.0f-tx)*ty;
        float w11=tx*ty;
        heat[(size_t)y0*n+(size_t)x0]+=units*w00;
        heat[(size_t)y0*n+(size_t)x1]+=units*w10;
        heat[(size_t)y1*n+(size_t)x0]+=units*w01;
        heat[(size_t)y1*n+(size_t)x1]+=units*w11;
    }
    float m=0.0f;
    for(float v:heat)m=std::max(m,v);
    if(m>1e-6f)for(float& v:heat)v/=m;
    return heat;
}

static const char* roleLabel(Role r){
    switch(r){
    case Role::Predator:  return "predator";
    case Role::Herbivore: return "herbivore";
    case Role::Omnivore:  return "omnivore";
    case Role::Unknown:   return "unknown";
    }
    return "unknown";
}

struct SimPdfReportData{
    std::string place;
    std::string generatedAt;
    float simClockSec=0.0f;
    float timeScaleSet=0.0f;
    float timeScaleEff=0.0f;
    int liveAgents=0;
    int livePopulation=0;
    int predAgents=0;
    int predPopulation=0;
    double detectRate=0.0;
    double killRate=0.0;
    int births=0,deaths=0,expired=0;
    float realismScore=0.0f;
    float realismDetect=0.0f,realismKill=0.0f,realismPredRate=0.0f;
    float realismCond=0.0f,realismHabitat=0.0f,realismPop=0.0f,realismConf=0.0f;
    TerrainStats terrain{};
    EnvContext env{};
    std::vector<float> popHistory;
    std::vector<float> predPopHistory;
    std::vector<float> activityHeat;
    int activityHeatN=0;
    std::vector<std::pair<std::string,int>> topSpecies;
};

static void pdfDrawTrendChart(PdfCanvas& pdf,float x,float y,float w,float h,
    const std::vector<float>& a,const std::vector<float>& b){
    pdf.fillRect(x,y,w,h,0.97f,0.98f,0.97f);
    pdf.strokeRect(x,y,w,h,0.8f,0.30f,0.35f,0.30f);
    if(a.size()<2&&b.size()<2)return;
    float maxV=1.0f;
    for(float v:a)maxV=std::max(maxV,v);
    for(float v:b)maxV=std::max(maxV,v);
    auto draw=[&](const std::vector<float>& s,float r,float g,float bcol){
        if(s.size()<2)return;
        for(size_t i=1;i<s.size();i++){
            float x0=x+w*((float)(i-1)/(float)(s.size()-1));
            float y0=y+h*(1.0f-fc(s[i-1]/maxV,0.0f,1.0f));
            float x1=x+w*((float)i/(float)(s.size()-1));
            float y1=y+h*(1.0f-fc(s[i]/maxV,0.0f,1.0f));
            pdf.line(x0,y0,x1,y1,1.1f,r,g,bcol);
        }
    };
    draw(a,0.16f,0.64f,0.20f);
    draw(b,0.86f,0.44f,0.20f);
}

static bool exportSimulationPdfV2(const std::string& path,const SimPdfReportData& d){
    PdfCanvas pdf(900.0f,620.0f);
    auto pct=[](double v){
        std::ostringstream os;
        os<<std::fixed<<std::setprecision(1)<<(v*100.0);
        return os.str();
    };
    auto f1=[](double v){
        std::ostringstream os;
        os<<std::fixed<<std::setprecision(1)<<v;
        return os.str();
    };
    auto f2=[](double v){
        std::ostringstream os;
        os<<std::fixed<<std::setprecision(2)<<v;
        return os.str();
    };

    pdf.fillRect(0,0,pdf.w,pdf.h,1.0f,1.0f,1.0f);
    pdf.fillRect(18,18,pdf.w-36,36,0.10f,0.26f,0.15f);
    pdf.text(28,28,17,"BiodiversityBoids Report v2",0.96f,0.98f,0.94f);
    pdf.text(586,28,10,"Generated: "+d.generatedAt,0.90f,0.95f,0.90f);

    pdf.fillRect(24,70,284,170,0.95f,0.97f,0.95f);
    pdf.strokeRect(24,70,284,170,0.8f,0.28f,0.36f,0.30f);
    pdf.text(34,84,12,"Run Summary");
    pdf.text(34,102,10,"Location: "+asciiClip(d.place,48));
    pdf.text(34,118,10,"Sim sec: "+f1(d.simClockSec)+"   Set/Eff: "+f1(d.timeScaleSet)+"x / "+f1(d.timeScaleEff)+"x");
    pdf.text(34,134,10,"Live dots/pop: "+std::to_string(d.liveAgents)+" / "+std::to_string(d.livePopulation));
    pdf.text(34,150,10,"Pred dots/pop: "+std::to_string(d.predAgents)+" / "+std::to_string(d.predPopulation));
    pdf.text(34,166,10,"Detect/Kill: "+pct(d.detectRate)+"% / "+pct(d.killRate)+"%");
    pdf.text(34,182,10,"Births/Deaths/Expired: "+std::to_string(d.births)+" / "+std::to_string(d.deaths)+" / "+std::to_string(d.expired));
    pdf.text(34,198,10,"Weather T/P/W: "+f2(d.env.weather.tempC)+"C  "+f2(d.env.weather.precipMm)+"mm  "+f2(d.env.weather.windMs)+"m/s");
    pdf.text(34,214,10,"Productivity: "+f2(d.env.productivity)+"   River: "+f2(d.env.riverFrac));

    pdf.fillRect(24,252,284,256,0.95f,0.97f,0.95f);
    pdf.strokeRect(24,252,284,256,0.8f,0.28f,0.36f,0.30f);
    pdf.text(34,266,12,"Realism Breakdown");
    struct RRow{const char* n;float v;};
    std::array<RRow,7> rr{{
        {"Overall",d.realismScore},{"Detect",d.realismDetect},{"Kill",d.realismKill},
        {"PredRate",d.realismPredRate},{"Condition",d.realismCond},{"Habitat",d.realismHabitat},{"Population",d.realismPop}
    }};
    float ry=286.0f;
    for(const auto& r:rr){
        float v=fc(r.v,0.0f,1.0f);
        pdf.fillRect(34,ry,168,12,0.92f,0.94f,0.92f);
        pdf.fillRect(34,ry,168*v,12,fl(0.62f,0.20f,v),fl(0.24f,0.60f,v),fl(0.18f,0.24f,v));
        pdf.strokeRect(34,ry,168,12,0.4f,0.30f,0.35f,0.30f);
        pdf.text(208,ry+1,9,std::string(r.n)+" "+pct(v)+"%");
        ry+=18.0f;
    }
    pdf.text(34,ry+4,9,"Runtime confidence "+pct(d.realismConf)+"%");

    pdf.text(326,84,12,"Population Trend");
    pdfDrawTrendChart(pdf,326,98,300,136,d.popHistory,d.predPopHistory);
    pdf.text(326,242,9,"green total, orange predator");

    pdf.text(326,266,12,"Terrain Mix");
    std::array<std::pair<const char*,float>,6> terr{{
        {"Water",d.terrain.water},{"Forest",d.terrain.forest},{"Grass",d.terrain.grass},
        {"Park",d.terrain.park},{"Urban",d.terrain.urban},{"Road",d.terrain.road}
    }};
    float maxTerr=0.001f;
    for(const auto& t:terr)maxTerr=std::max(maxTerr,t.second);
    float ty=286.0f;
    for(const auto& t:terr){
        float w=260.0f*fc(t.second/maxTerr,0.0f,1.0f);
        pdf.fillRect(326,ty,262,12,0.93f,0.95f,0.93f);
        pdf.fillRect(326,ty,w,12,0.24f,0.58f,0.30f);
        pdf.strokeRect(326,ty,262,12,0.4f,0.30f,0.35f,0.30f);
        std::ostringstream ls;
        ls<<t.first<<" "<<std::fixed<<std::setprecision(3)<<t.second;
        pdf.text(592,ty+1,8,ls.str());
        ty+=17.0f;
    }

    pdf.text(646,84,12,"Activity Snapshot");
    if(!d.activityHeat.empty()&&d.activityHeatN>0)pdfDrawHeatmap(pdf,646,98,230,d.activityHeat,d.activityHeatN);
    pdf.text(646,338,12,"Top Species (represented pop)");
    int nTop=std::min(7,(int)d.topSpecies.size());
    int maxPop=1;
    for(int i=0;i<nTop;i++)maxPop=std::max(maxPop,d.topSpecies[(size_t)i].second);
    float sy=358.0f;
    for(int i=0;i<nTop;i++){
        const auto& it=d.topSpecies[(size_t)i];
        float bw=208.0f*fc((float)it.second/(float)maxPop,0.0f,1.0f);
        pdf.fillRect(646,sy,210,11,0.93f,0.95f,0.93f);
        pdf.fillRect(646,sy,bw,11,0.20f,0.54f,0.32f);
        pdf.strokeRect(646,sy,210,11,0.4f,0.35f,0.40f,0.35f);
        pdf.text(646,sy+1,8,asciiClip(it.first,20));
        pdf.text(860,sy+1,8,std::to_string(it.second),0.18f,0.24f,0.18f);
        sy+=15.0f;
    }

    return writePdfPage(path,pdf.w,pdf.h,pdf.str());
}

struct TelemetryCsvExporter{
    bool enabled=false;
    double intervalSec=1.0;
    std::ofstream out;
    std::string runId;
    std::string place;
    float halfDeg=0.0f;
    uint32_t seed=0;
    TerrainStats terrain{};
    EnvContext env{};
    RealismBenchmarkProfile benchmark{};
    std::vector<std::string> numericCols;
    std::unordered_map<std::string,std::vector<double>> prevByKey;

    static std::string esc(const std::string& s){
        bool needsQuote=false;
        for(char c:s){
            if(c==','||c=='"'||c=='\n'||c=='\r'){needsQuote=true;break;}
        }
        if(!needsQuote)return s;
        std::string outS;
        outS.reserve(s.size()+4);
        outS.push_back('"');
        for(char c:s){
            if(c=='"')outS.push_back('"');
            outS.push_back(c);
        }
        outS.push_back('"');
        return outS;
    }

    bool openFile(const std::string& path,const std::string& placeIn,float halfDegIn,uint32_t seedIn,
                  double intervalIn,const TerrainStats& terrainIn,const EnvContext& envIn,
                  const RealismBenchmarkProfile& benchmarkIn){
        fs::path p(path);
        if(p.has_parent_path()){
            std::error_code ec;
            fs::create_directories(p.parent_path(),ec);
        }
        out.open(path,std::ios::out|std::ios::trunc);
        if(!out.good())return false;
        enabled=true;
        intervalSec=std::max(0.1,intervalIn);
        prevByKey.clear();
        place=placeIn;
        halfDeg=halfDegIn;
        seed=seedIn;
        terrain=terrainIn;
        env=envIn;
        benchmark=benchmarkIn;
        long long ms=(long long)std::chrono::duration_cast<std::chrono::milliseconds>(
            std::chrono::system_clock::now().time_since_epoch()).count();
        runId="run_"+std::to_string(ms);
        numericCols={
            "sim_time_sec","sim_day_frac","time_scale_set","time_scale_eff",
            "global_live_agents","global_live_pop","global_pred_agents","global_pred_pop",
            "global_prey_agents","global_prey_pop",
            "row_live_agents","row_live_pop",
            "row_mean_hunger","row_mean_energy","row_mean_stamina","row_mean_age_norm",
            "row_mean_kill_budget","row_mean_chase_fatigue",
            "row_calibr_pred","row_calibr_home","row_target_kills_per_day","row_kill_budget_per_day","row_attack_interval_sec",
            "row_trait_confidence","row_runtime_confidence",
            "dem_births_total","dem_deaths_total","dem_expired_total",
            "detect_attempts_total","detect_hits_total","pred_attempts_total","pred_kills_total",
            "detect_rate_window","kill_rate_window","realism_score",
            "terrain_water","terrain_wet","terrain_forest","terrain_grass","terrain_park","terrain_farm",
            "terrain_urban","terrain_road","terrain_river",
            "env_season","env_productivity","env_river_frac","env_temp_c","env_precip_mm","env_wind_ms",
            "env_elev_mean_m","env_elev_relief_m",
            "val_detect_good_lo","val_detect_good_hi","val_kill_good_lo","val_kill_good_hi",
            "val_pred_kpd_ref","val_pop_drift_soft",
            "entity_units","entity_pos_x","entity_pos_y",
            "entity_tc_food","entity_tc_cover","entity_tc_risk","entity_tc_water","entity_tc_human","entity_tc_slope"
        };
        out<<"run_id,place,halfdeg,seed,row_type,sample_idx,species_index,entity_id,scientific_name,common_name,role,class_name";
        for(const auto& c:numericCols)out<<","<<c;
        for(const auto& c:numericCols)out<<",d_"<<c;
        out<<"\n";
        return true;
    }

    void writeRow(uint64_t sampleIdx,const std::string& rowType,int speciesIndex,
                  const SpeciesInfo* sp,const std::vector<double>& vals,long long entityId=-1){
        if(!enabled||!out.good())return;
        if(vals.size()!=numericCols.size())return;
        std::string key=rowType+":"+std::to_string(speciesIndex);
        if(entityId>=0)key+=":"+std::to_string(entityId);
        auto it=prevByKey.find(key);
        bool havePrev=it!=prevByKey.end()&&it->second.size()==vals.size();
        out<<esc(runId)<<","<<esc(place)<<","
           <<std::fixed<<std::setprecision(6)<<halfDeg<<","<<seed<<","
           <<esc(rowType)<<","<<sampleIdx<<","<<speciesIndex<<","
           <<(entityId>=0?std::to_string(entityId):std::string())<<","
           <<esc(sp?sp->scientificName:"")<<","
           <<esc(sp?sp->commonName:"")<<","
           <<esc(sp?roleLabel(sp->role):"global")<<","
           <<esc(sp?sp->className:"");
        for(double v:vals){
            if(std::isfinite(v))out<<","<<std::fixed<<std::setprecision(6)<<v;
            else out<<",";
        }
        for(size_t i=0;i<vals.size();i++){
            double d=0.0;
            if(havePrev&&std::isfinite(vals[i])&&std::isfinite(it->second[i]))d=vals[i]-it->second[i];
            out<<","<<std::fixed<<std::setprecision(6)<<d;
        }
        out<<"\n";
        prevByKey[key]=vals;
    }
};

static std::vector<SpeciesInfo> builtInSpecies(){
    std::vector<SpeciesInfo> species;
    auto add=[&](const char* common,const char* sci,const char* cls,Role role,int sightings){
        SpeciesInfo sp;
        sp.commonName=common;
        sp.scientificName=sci;
        sp.className=cls;
        sp.role=role;
        sp.sightings=sightings;
        species.push_back(sp);
    };
    add("Gray Squirrel","Sciurus carolinensis","Mammalia",Role::Herbivore,260);
    add("Eastern Cottontail","Sylvilagus floridanus","Mammalia",Role::Herbivore,170);
    add("American Crow","Corvus brachyrhynchos","Aves",Role::Omnivore,140);
    add("Red-tailed Hawk","Buteo jamaicensis","Aves",Role::Predator,90);
    return species;
}

static void launchCharCallback(GLFWwindow* win,unsigned int cp){
    auto* target=reinterpret_cast<std::string*>(glfwGetWindowUserPointer(win));
    if(!target)return;
    if(cp>=32&&cp<=126&&target->size()<110)target->push_back((char)cp);
}

static LaunchResult runLaunchGUI(GLFWwindow* win,const CliOptions& cli){
    LaunchResult res;
    const int kTopSpecies=8;
    std::string query=trimCopy(cli.place);
    if(query.empty())query="Central Park, New York";
    float halfDeg=cli.halfDeg;
    float timeScale=cli.timeScale;
    bool useCandidateBBox=true;
    std::vector<std::string> presets={
        "Central Park, New York",
        "Yellowstone National Park",
        "Yosemite National Park",
        "Everglades National Park",
        "Serengeti National Park",
        "Kruger National Park"
    };
    std::vector<GeocodeCandidate> cands=geocodeCandidates(query,6);
    int sel=0;
    bool dirty=false;
    std::string status=cands.empty()?"No matches yet. Type and press ENTER."
                                    :"Use UP/DOWN and click LAUNCH (or F10).";
    if(cli.offline)status="Offline mode active: using cache and built-in locations.";
    TextRenderer tr;tr.init();
    RectRenderer rr;rr.init();
    std::string lastQuery=query;
    int chosenIdx=-1;

    void* prevPtr=glfwGetWindowUserPointer(win);
    GLFWcharfun prevCb=glfwSetCharCallback(win,launchCharCallback);
    glfwSetWindowUserPointer(win,&query);

    auto finishInput=[&](){
        glfwSetWindowUserPointer(win,prevPtr);
        glfwSetCharCallback(win,prevCb);
    };
    auto doSearch=[&](){
        cands=geocodeCandidates(query,6);
        sel=0;
        dirty=false;
        status=cands.empty()?"No results. Refine query or use a preset."
                            :"Search complete. Pick a row and launch.";
    };
    auto keyOnce=[&](int key,bool& prev){
        bool cur=glfwGetKey(win,key)==GLFW_PRESS;
        bool fire=cur&&!prev;
        prev=cur;
        return fire;
    };
    bool pEsc=false,pEnter=false,pEnterKP=false,pBack=false,pUp=false,pDown=false,pR=false,pF5=false,pB=false,pF10=false,pF2=false;
    bool pLB=false,pRB=false,pMinus=false,pEq=false;
    bool pMouseL=false;
    std::array<bool,6> pNum{};

    while(!glfwWindowShouldClose(win)){
        glfwPollEvents();
        if(query!=lastQuery){dirty=true;lastQuery=query;}

        if(keyOnce(GLFW_KEY_ESCAPE,pEsc)){finishInput();return res;}
        if(keyOnce(GLFW_KEY_F2,pF2)){
            finishInput();
            res.compareRequested=true;
            return res;
        }
        if(keyOnce(GLFW_KEY_BACKSPACE,pBack)&&!query.empty()){query.pop_back();dirty=true;}
        if(keyOnce(GLFW_KEY_B,pB))useCandidateBBox=!useCandidateBBox;
        if(keyOnce(GLFW_KEY_LEFT_BRACKET,pLB))halfDeg=fc(halfDeg*0.88f,0.01f,0.5f);
        if(keyOnce(GLFW_KEY_RIGHT_BRACKET,pRB))halfDeg=fc(halfDeg*1.12f,0.01f,0.5f);
        if(keyOnce(GLFW_KEY_MINUS,pMinus))timeScale=fc(timeScale/1.22f,1.0f,500.0f);
        if(keyOnce(GLFW_KEY_EQUAL,pEq))timeScale=fc(timeScale*1.22f,1.0f,500.0f);
        if(keyOnce(GLFW_KEY_R,pR)||keyOnce(GLFW_KEY_F5,pF5))doSearch();
        if(keyOnce(GLFW_KEY_UP,pUp)&&!cands.empty())sel=(sel-1+(int)cands.size())%(int)cands.size();
        if(keyOnce(GLFW_KEY_DOWN,pDown)&&!cands.empty())sel=(sel+1)%(int)cands.size();
        for(int i=0;i<6;i++){
            int key=GLFW_KEY_1+i;
            if(keyOnce(key,pNum[i])){
                query=presets[i];
                dirty=true;
                doSearch();
            }
        }
        bool enterHit=keyOnce(GLFW_KEY_ENTER,pEnter)||keyOnce(GLFW_KEY_KP_ENTER,pEnterKP);
        if(enterHit)doSearch();

        int sw=0,sh=0;glfwGetFramebufferSize(win,&sw,&sh);
        float ui=uiScaleFromViewport(sw,sh);
        float textScale=fc(ui*1.08f,1.0f,1.75f);
        tr.setScale(textScale);
        glViewport(0,0,sw,sh);
        glClearColor(0.045f,0.08f,0.07f,1.0f);
        glClear(GL_COLOR_BUFFER_BIT);

        float panelW=std::min(1220.0f*ui,std::max(340.0f,sw-48.0f*ui));
        float panelX=(sw-panelW)*0.5f;
        float panelY=30.0f*ui;
        float panelH=sh-panelY*2.0f;
        float launchW=168.0f*ui,launchH=30.0f*ui;
        float launchX=panelX+panelW-launchW-20.0f*ui;
        float launchY=panelY+panelH-launchH-16.0f*ui;
        float listY=panelY+164.0f*ui,rowH=30.0f*ui;
        int maxRows=std::max(0,(int)((panelY+panelH-listY-44.0f*ui)/std::max(1.0f,rowH)));
        int rows=std::min(std::min(12,maxRows),(int)cands.size());

        double mx=0.0,my=0.0;
        glfwGetCursorPos(win,&mx,&my);
        bool mouseCur=glfwGetMouseButton(win,GLFW_MOUSE_BUTTON_LEFT)==GLFW_PRESS;
        bool mouseClick=mouseCur&&!pMouseL;
        pMouseL=mouseCur;
        auto inRect=[&](double x,double y,float rx,float ry,float rw,float rh){
            return x>=rx&&x<=rx+rw&&y>=ry&&y<=ry+rh;
        };
        if(mouseClick&&inRect(mx,my,panelX+16.0f*ui,listY,panelW-32.0f*ui,rowH*rows)){
            int i=(int)((my-listY)/rowH);
            if(i>=0&&i<rows)sel=i;
        }
        bool canLaunch=!dirty&&!cands.empty();
        bool launchHit=keyOnce(GLFW_KEY_F10,pF10)||(
            mouseClick&&inRect(mx,my,launchX,launchY,launchW,launchH));
        if(launchHit){
            if(dirty){
                doSearch();
                status="Search refreshed. Press LAUNCH again.";
            }else if(!cands.empty()){
                chosenIdx=sel;
                break;
            }else{
                status="No result selected. Search first.";
            }
        }

        rr.clear();
        rr.addRect(panelX,panelY,panelX+panelW,panelY+panelH,(float)sw,(float)sh,0.08f,0.11f,0.09f,0.92f);
        rr.addRect(panelX,panelY,panelX+panelW,panelY+30.0f*ui,(float)sw,(float)sh,0.09f,0.32f,0.16f,1.0f);
        rr.addRect(panelX+18.0f*ui,panelY+56.0f*ui,panelX+panelW-18.0f*ui,panelY+86.0f*ui,(float)sw,(float)sh,0.14f,0.18f,0.16f,0.95f);
        rr.addRect(launchX,launchY,launchX+launchW,launchY+launchH,(float)sw,(float)sh,
                   canLaunch?0.20f:0.14f,canLaunch?0.52f:0.20f,canLaunch?0.24f:0.16f,0.98f);
        rr.draw();

        tr.clear();
        tr.addStr("LOCATION SELECTOR",panelX+8.0f*ui,panelY+8.0f*ui,(float)sw,(float)sh,1,1,1,1.8f);
        tr.addStr("Search-only launcher",panelX+20.0f*ui,panelY+38.0f*ui,(float)sw,(float)sh,0.78f,0.88f,0.82f,1.2f);
        tr.addStr("LAUNCH (F10)",launchX+18.0f*ui,launchY+7.0f*ui,(float)sw,(float)sh,0.95f,0.98f,0.92f,1.1f);
        std::string qLine=asciiClip("Query: "+query+(dirty?" *":"")+"_",104);
        tr.addStr(qLine,panelX+22.0f*ui,panelY+62.0f*ui,(float)sw,(float)sh,0.96f,0.97f,0.90f,1.45f);
        std::ostringstream set;
        set<<std::fixed<<std::setprecision(3)
           <<"Area [ ]: "<<halfDeg<<" deg   Speed +/-: "<<std::setprecision(1)<<timeScale
           <<"x   BBox mode(B): "<<(useCandidateBBox?"Candidate":"Fixed");
        tr.addStr(asciiClip(set.str(),104),panelX+20.0f*ui,panelY+86.0f*ui,(float)sw,(float)sh,0.72f,0.84f,0.75f,1.2f);
        tr.addStr("ENTER searches. Launch is separate (button/F10).",panelX+20.0f*ui,panelY+106.0f*ui,(float)sw,(float)sh,0.72f,0.80f,0.76f,1.1f);
        tr.addStr("Presets: 1 Central Park  2 Yellowstone  3 Yosemite  4 Everglades  5 Serengeti  6 Kruger",
                  panelX+20.0f*ui,panelY+126.0f*ui,(float)sw,(float)sh,0.70f,0.78f,0.72f,1.08f);
        tr.addStr(asciiClip(status,108),panelX+20.0f*ui,panelY+146.0f*ui,(float)sw,(float)sh,0.90f,0.82f,0.30f,1.20f);
        for(int i=0;i<rows;i++){
            float y0=listY+i*rowH;
            if(i==sel){
                rr.clear();
                rr.addRect(panelX+16.0f*ui,y0-2.0f*ui,panelX+panelW-16.0f*ui,y0+rowH-4.0f*ui,(float)sw,(float)sh,0.20f,0.26f,0.19f,0.95f);
                rr.draw();
            }
            const auto& c=cands[i];
            std::string meta=" ["+asciiClip(c.cls,12)+"/"+asciiClip(c.type,12)+"]";
            std::string line=std::to_string(i+1)+". "+asciiClip(c.displayName,70)+meta;
            tr.addStr(asciiClip(line,102),panelX+22.0f*ui,y0+1.0f*ui,(float)sw,(float)sh,
                      i==sel?0.98f:0.82f,i==sel?0.98f:0.86f,i==sel?0.88f:0.78f,1.25f);
        }
        tr.addStr("F2 compare panel   ESC cancel",panelX+20.0f*ui,panelY+panelH-26.0f*ui,(float)sw,(float)sh,0.72f,0.72f,0.72f,1.2f);
        tr.draw();

        glfwSwapBuffers(win);
    }
    finishInput();
    if(chosenIdx<0||chosenIdx>=(int)cands.size())return res;
    GeocodeCandidate chosen=cands[chosenIdx];
    std::string place=chosen.displayName.empty()?query:chosen.displayName;
    LatLon ll=chosen.ll;
    float launchHalf=halfDeg;
    if(useCandidateBBox&&chosen.hasBBox){
        double latHalf=std::abs(chosen.bbox.n-chosen.bbox.s)*0.5;
        double lonHalf=std::abs(chosen.bbox.e-chosen.bbox.w)*0.5;
        float inferred=(float)std::max(latHalf,lonHalf);
        if(std::isfinite(inferred))launchHalf=fc(inferred,0.01f,0.5f);
    }
    auto drawStage=[&](const std::string& title,const std::string& detail,float sec){
        int sw=0,sh=0;glfwGetFramebufferSize(win,&sw,&sh);
        float ui=uiScaleFromViewport(sw,sh);
        tr.setScale(fc(ui*1.08f,1.0f,1.7f));
        glViewport(0,0,sw,sh);
        glClearColor(0.05f,0.09f,0.08f,1.0f);
        glClear(GL_COLOR_BUFFER_BIT);
        float panelW=std::min(860.0f*ui,std::max(340.0f,sw-80.0f*ui));
        float panelH=136.0f*ui;
        float x=(sw-panelW)*0.5f;
        float y=(sh-panelH)*0.5f;
        float pulse=0.15f+0.85f*(0.5f+0.5f*sinf(sec*3.0f));
        rr.clear();
        rr.addRect(x,y,x+panelW,y+panelH,(float)sw,(float)sh,0.08f,0.11f,0.09f,0.94f);
        rr.addRect(x,y,x+panelW,y+24.0f*ui,(float)sw,(float)sh,0.08f,0.30f,0.16f,1.0f);
        rr.addRect(x+18.0f*ui,y+94.0f*ui,x+panelW-18.0f*ui,y+110.0f*ui,(float)sw,(float)sh,0.14f,0.18f,0.16f,0.95f);
        rr.addRect(x+18.0f*ui,y+94.0f*ui,x+18.0f*ui+(panelW-36.0f*ui)*pulse,y+110.0f*ui,(float)sw,(float)sh,0.22f,0.66f,0.34f,1.0f);
        rr.draw();
        tr.clear();
        tr.addStr("LOADING",x+8.0f*ui,y+5.0f*ui,(float)sw,(float)sh,1,1,1,1.5f);
        tr.addStr(asciiClip(title,90),x+20.0f*ui,y+42.0f*ui,(float)sw,(float)sh,0.95f,0.95f,0.90f,1.6f);
        tr.addStr(asciiClip(detail,90),x+20.0f*ui,y+68.0f*ui,(float)sw,(float)sh,0.78f,0.86f,0.80f,1.3f);
        tr.draw();
        glfwSwapBuffers(win);
    };
    auto waitProgress=[&](auto& fut,const std::string& title,const std::string& detail){
        auto t0=std::chrono::steady_clock::now();
        while(fut.wait_for(std::chrono::milliseconds(0))!=std::future_status::ready){
            glfwPollEvents();
            float sec=std::chrono::duration<float>(std::chrono::steady_clock::now()-t0).count();
            drawStage(title,detail,sec);
            std::this_thread::sleep_for(std::chrono::milliseconds(16));
        }
    };

    BBox bb=bboxAround(ll,launchHalf);
    auto speciesFuture=std::async(std::launch::async,[&](){return discoverSpecies(bb,kTopSpecies);});
    waitProgress(speciesFuture,"Discovering Species","querying GBIF top species...");
    auto specs=speciesFuture.get();
    if(specs.empty()){
        float retryHalf=std::min(0.20f,std::max(0.08f,launchHalf*2.0f));
        if(retryHalf>launchHalf+1e-5f){
            logW("No species in initial bbox; retrying with wider area.");
            bb=bboxAround(ll,retryHalf);
            auto retryFuture=std::async(std::launch::async,[&](){return discoverSpecies(bb,kTopSpecies);});
            waitProgress(retryFuture,"Discovering Species","no results yet, retrying wider area...");
            specs=retryFuture.get();
        }
    }
    if(specs.empty()){
        if(cli.strictLive){
            logE("No live GBIF species discovered (--strict-live enabled).");
            return res;
        }
        logW("No live GBIF species discovered; using built-in starter species.");
        specs=builtInSpecies();
    }
    if(!hasPredatorSpecies(specs)){
        logW("No predator in top species; searching additional predator candidate.");
        auto predFuture=std::async(std::launch::async,[&](){
            return discoverPredatorCandidate(bb,std::max(220,kTopSpecies*40));
        });
        waitProgress(predFuture,"Finding Predator","searching additional predator candidate...");
        auto pred=predFuture.get();
        if(!pred){
            float expand=std::min(0.25f,std::max(launchHalf*2.5f,0.12f));
            BBox wider=bboxAround(ll,expand);
            logW("Retrying predator discovery with wider bbox.");
            auto predRetryFuture=std::async(std::launch::async,[&](){
                return discoverPredatorCandidate(wider,std::max(300,kTopSpecies*55));
            });
            waitProgress(predRetryFuture,"Finding Predator","retrying wider predator search...");
            pred=predRetryFuture.get();
        }
        if(pred){
            injectPredatorSpecies(specs,*pred,kTopSpecies);
            logI("Predator guaranteed with live species: "+pred->scientificName);
        }else if(cli.strictLive){
            logE("No live predator discovered (--strict-live enabled).");
            return res;
        }else{
            SpeciesInfo fallbackPred=builtInSpecies().back();
            injectPredatorSpecies(specs,fallbackPred,kTopSpecies);
            logW("Using fallback predator species: "+fallbackPred.scientificName);
        }
    }

    assignColours(specs);
    for(auto& sp:specs)assignParams(sp);
    {
        int low=0;float confSum=0.0f;
        std::string lowNames;
        for(const auto& sp:specs){
            confSum+=sp.traitConfidence;
            if(sp.traitConfidence<0.46f){
                low++;
                if(lowNames.size()<120){
                    if(!lowNames.empty())lowNames+=", ";
                    lowNames+=sp.commonName.empty()?sp.scientificName:sp.commonName;
                }
            }
        }
        float mean=specs.empty()?0.0f:confSum/specs.size();
        logI("Trait coverage confidence mean: "+std::to_string((int)std::round(mean*100.0f))+"%");
        if(low>0)logW("Low trait coverage retained ("+std::to_string(low)+"): "+lowNames);
    }

    res.launched=true;
    res.place=place;
    res.species=std::move(specs);
    res.bbox=bb;
    res.center=ll;
    res.timeScale=timeScale;
    return res;
}

struct CompareSetupResult{
    bool launched=false;
    std::string placeA;
    std::string placeB;
    float halfDeg=0.05f;
    float periodSec=900.0f;
};

struct CompareRunSummary{
    std::string place;
    int speciesCount=0;
    int predatorSpecies=0;
    int preySpecies=0;
    int finalAgents=0;
    int finalPopulation=0;
    double meanPopulation=0.0;
    double meanPredPopulation=0.0;
    double meanHunger=0.0;
    double meanEnergy=0.0;
    double meanStamina=0.0;
    double detectRate=0.0;
    double killRate=0.0;
    double predKills=0.0;
    double births=0.0;
    double deaths=0.0;
    double expired=0.0;
    double realism=0.0;
    TerrainStats terrain{};
    EnvContext env{};
    int heatN=64;
    std::vector<float> heat;
};

struct CompareInputCtx{
    std::string* a=nullptr;
    std::string* b=nullptr;
    int* active=nullptr;
};

static void compareSetupCharCallback(GLFWwindow* win,unsigned int cp){
    auto* ctx=reinterpret_cast<CompareInputCtx*>(glfwGetWindowUserPointer(win));
    if(!ctx||!ctx->active)return;
    if(cp<32||cp>126)return;
    std::string* target=*ctx->active==0?ctx->a:ctx->b;
    if(!target)return;
    if(target->size()<120)target->push_back((char)cp);
}

static bool prepareLaunchFromPlace(const std::string& place,float halfDeg,bool strictLive,LaunchResult& out){
    std::string q=trimCopy(place);
    if(q.empty())return false;
    auto llOpt=geocode(q);
    if(!llOpt){
        logE("Geocode failed for: "+q);
        return false;
    }
    LatLon ll=*llOpt;
    BBox bb=bboxAround(ll,halfDeg);
    const int kTopSpecies=8;
    auto specs=discoverSpecies(bb,kTopSpecies);
    if(specs.empty()){
        float retryHalf=std::min(0.20f,std::max(0.08f,halfDeg*2.0f));
        if(retryHalf>halfDeg+1e-5f){
            logW("No species in initial bbox for "+q+"; retrying with wider area.");
            bb=bboxAround(ll,retryHalf);
            specs=discoverSpecies(bb,kTopSpecies);
        }
    }
    if(specs.empty()){
        if(strictLive){
            logE("No live GBIF species discovered for "+q+" (--strict-live enabled).");
            return false;
        }
        logW("No live GBIF species discovered for "+q+"; using built-in starter species.");
        specs=builtInSpecies();
    }
    if(!hasPredatorSpecies(specs)){
        auto pred=discoverPredatorCandidate(bb,std::max(220,kTopSpecies*40));
        if(!pred){
            float expand=std::min(0.25f,std::max(halfDeg*2.5f,0.12f));
            pred=discoverPredatorCandidate(bboxAround(ll,expand),std::max(300,kTopSpecies*55));
        }
        if(pred){
            injectPredatorSpecies(specs,*pred,kTopSpecies);
            logI("Predator guaranteed with live species: "+pred->scientificName);
        }else if(strictLive){
            logE("No live predator discovered for "+q+" (--strict-live enabled).");
            return false;
        }else{
            SpeciesInfo fallbackPred=builtInSpecies().back();
            injectPredatorSpecies(specs,fallbackPred,kTopSpecies);
            logW("Using fallback predator species: "+fallbackPred.scientificName);
        }
    }
    assignColours(specs);
    for(auto& sp:specs)assignParams(sp);
    out.launched=true;
    out.compareRequested=false;
    out.place=q;
    out.species=std::move(specs);
    out.bbox=bb;
    out.center=ll;
    out.timeScale=40.0f;
    return true;
}

static CompareRunSummary runHeadlessCompareScenario(const LaunchResult& lr,float simSeconds){
    CompareRunSummary out;
    out.place=lr.place;
    out.heat.assign((size_t)out.heatN*out.heatN,0.0f);
    std::vector<SpeciesInfo> species=lr.species;
    int mapRes=96;

    GeoProj proj(lr.bbox);
    std::vector<OPoly>polys;
    std::vector<OLine>lines;
    if(auto raw=fetchOverpass(lr.bbox))parseOverpass(*raw,proj,polys,lines);
    Grid grid(mapRes,mapRes);
    grid.applyPolys(polys);
    grid.applyLines(lines);
    grid.bake();
    out.terrain=summarizeTerrain(grid);
    out.env=buildEnvContext(lr.bbox,lr.center,grid,std::nullopt,std::nullopt);
    applyEnvToSpecies(species,out.env);

    for(const auto& sp:species){
        if(sp.role==Role::Predator)out.predatorSpecies++;
        else out.preySpecies++;
    }
    out.speciesCount=(int)species.size();

    std::vector<Density> densities;
    densities.reserve(species.size());
    for(size_t i=0;i<species.size();i++)densities.emplace_back(mapRes,mapRes);
    for(int si=0;si<(int)species.size();si++){
        Density df=buildDensityFromGBIF(lr.bbox,proj,species[(size_t)si].scientificName,mapRes,220);
        double sum=0.0;
        for(float v:df.raw())sum+=v;
        if(sum<1e-6)df=buildHabitatFallback(grid,mapRes,species[(size_t)si]);
        densities[(size_t)si]=std::move(df);
    }

    std::vector<int> spawnCounts(species.size(),0);
    int totalSightings=0;
    for(const auto& sp:species)totalSightings+=std::max(1,sp.sightings);
    int visualBudget=150;
    float prodBoost=fl(0.85f,1.35f,fc((out.env.productivity-0.55f)/1.10f,0.0f,1.0f));
    int maxAgentCapacity=0;
    std::vector<int>representedTarget(species.size(),0);
    for(int si=0;si<(int)species.size();si++){
        bool isPred=species[(size_t)si].role==Role::Predator;
        float frac=(float)species[(size_t)si].sightings/std::max(1,totalSightings);
        int cnt=isPred?std::max(1,(int)(frac*(visualBudget*0.16f)))
                      :std::max(4,(int)(frac*visualBudget));
        cnt=std::min(cnt,isPred?8:32);
        int rep=cnt;
        if(!isPred){
            float mult=species[(size_t)si].role==Role::Herbivore?4.6f:3.6f;
            rep=(int)std::round(species[(size_t)si].sightings*mult*prodBoost);
            rep=std::max(rep,cnt);
            rep=std::min(rep,6000);
        }
        cnt=std::max(1,std::min(cnt,rep));
        spawnCounts[(size_t)si]=cnt;
        representedTarget[(size_t)si]=rep;
        maxAgentCapacity+=cnt;
    }

    Density predatorSpawn=buildPredatorSpawnDensity(densities,species,mapRes);
    std::mt19937 rng((uint32_t)fnv64(lr.place));
    std::uniform_real_distribution<float>uni01(0.0f,1.0f);
    std::uniform_real_distribution<float>ang(0.0f,2*kPi);

    std::vector<Agent>agents;
    agents.reserve((size_t)std::max(1,maxAgentCapacity));
    uint32_t nextId=1;
    for(int si=0;si<(int)species.size();si++){
        bool isPred=species[(size_t)si].role==Role::Predator;
        int cnt=std::max(1,spawnCounts[(size_t)si]);
        int rep=std::max(cnt,representedTarget[(size_t)si]);
        int unitsBase=std::max(1,rep/cnt);
        int rem=std::max(0,rep-unitsBase*cnt);
        for(int i=0;i<cnt;i++){
            Vec2 p=isPred&&uni01(rng)<0.85f?sampleDensity(predatorSpawn,rng):sampleDensity(densities[(size_t)si],rng);
            float a=ang(rng);
            Agent ag;
            ag.id=nextId++;
            ag.spIdx=si;
            ag.units=isPred?1:(unitsBase+(i<rem?1:0));
            ag.pos=p;
            ag.home=p;
            ag.vel=Vec2(cosf(a)*species[(size_t)si].maxSpd*0.2f,sinf(a)*species[(size_t)si].maxSpd*0.2f);
            ag.wandAng=a;
            ag.alive=true;
            ag.terrR=isPred?0.46f:0.20f;
            ag.hunger=isPred?0.5f:0.15f;
            ag.energy=isPred?0.86f:0.92f;
            ag.stamina=1.0f;
            ag.attackCd=isPred?species[(size_t)si].attackIntervalSec*fl(0.10f,0.50f,uni01(rng)):0.0f;
            ag.chaseFatigue=isPred?fl(0.03f,0.16f,uni01(rng)):0.0f;
            ag.killBudget=isPred?species[(size_t)si].killBudgetPerDay*fl(0.35f,0.85f,uni01(rng)):0.0f;
            ag.feedCd=species[(size_t)si].feedIntervalSec*uni01(rng);
            ag.ageNorm=isPred?fl(0.22f,0.76f,uni01(rng)):fl(0.12f,0.72f,uni01(rng));
            ag.reproCd=fl(1800.0f,10800.0f,uni01(rng));
            ag.memFoodPos=p;ag.memSafePos=p;ag.memPreyPos=p;
            ag.memFoodQ=0.25f;ag.memSafeQ=0.25f;ag.memPreyQ=0.0f;
            ag.stateDecideCd=fl(1.0f,6.0f,uni01(rng));
            ag.stateSpdMul=fc((isPred?1.05f:0.95f)+(uni01(rng)-0.5f)*0.24f,0.55f,1.45f);
            ag.stateTurnMul=fc((species[(size_t)si].body==BodyType::Aerial?0.78f:1.0f)+(uni01(rng)-0.5f)*0.26f,0.50f,1.55f);
            ag.lodPhase=(uint8_t)(rng()&3);
            agents.push_back(ag);
        }
    }

    SHash sh(48);
    SimMetrics metricsTotal{};
    std::vector<int>predKills(species.size(),0);
    std::vector<float>homeDist(species.size(),0.0f);
    std::vector<float>homeSamples(species.size(),0.0f);
    float dt=0.08f;
    simSeconds=fc(simSeconds,120.0f,7200.0f);
    int steps=std::max(1,(int)std::ceil(simSeconds/dt));
    float simClock=0.0f;
    int sampleN=0;
    double popSum=0.0,predPopSum=0.0,hungerSum=0.0,energySum=0.0,staminaSum=0.0;
    int demoBirths=0,demoDeaths=0,demoExpired=0;

    for(int s=0;s<steps;s++){
        float dayFrac=fmodf(simClock/86400.0f,1.0f);
        updateSim(agents,species,grid,sh,dt,dayFrac,rng,(uint64_t)s,predKills,homeDist,homeSamples,metricsTotal);
        DemographyDelta dd=applyPopulationDynamics(agents,species,rng,dt);
        demoBirths+=dd.births;
        demoDeaths+=dd.deaths;
        demoExpired+=dd.expiredAgents;
        simClock+=dt;
        if((s%2)==0){
            int totalPop=0,predPop=0;
            double h=0.0,e=0.0,st=0.0;
            int liveAgents=0;
            for(const auto& a:agents){
                if(!a.alive)continue;
                int units=std::max(1,a.units);
                totalPop+=units;
                if(species[(size_t)a.spIdx].role==Role::Predator)predPop+=units;
                h+=a.hunger;e+=a.energy;st+=a.stamina;liveAgents++;
                float fx=fc(a.pos.x*(out.heatN-1),0.0f,(float)(out.heatN-1));
                float fy=fc((1.0f-a.pos.y)*(out.heatN-1),0.0f,(float)(out.heatN-1));
                int x0=(int)fx;
                int y0=(int)fy;
                int x1=std::min(x0+1,out.heatN-1);
                int y1=std::min(y0+1,out.heatN-1);
                float tx=fx-x0,ty=fy-y0;
                float w00=(1.0f-tx)*(1.0f-ty);
                float w10=tx*(1.0f-ty);
                float w01=(1.0f-tx)*ty;
                float w11=tx*ty;
                out.heat[(size_t)y0*out.heatN+(size_t)x0]+=units*w00;
                out.heat[(size_t)y0*out.heatN+(size_t)x1]+=units*w10;
                out.heat[(size_t)y1*out.heatN+(size_t)x0]+=units*w01;
                out.heat[(size_t)y1*out.heatN+(size_t)x1]+=units*w11;
            }
            popSum+=totalPop;
            predPopSum+=predPop;
            if(liveAgents>0){
                hungerSum+=h/liveAgents;
                energySum+=e/liveAgents;
                staminaSum+=st/liveAgents;
            }
            sampleN++;
        }
    }

    out.births=demoBirths;
    out.deaths=demoDeaths;
    out.expired=demoExpired;
    out.predKills=metricsTotal.predKills;
    out.detectRate=metricsTotal.detectAttempts>1e-6?metricsTotal.detectHits/metricsTotal.detectAttempts:0.0;
    out.killRate=metricsTotal.predAttempts>1e-6?metricsTotal.predKills/metricsTotal.predAttempts:0.0;

    int finalPop=0,finalAgents=0;
    for(const auto& a:agents){
        if(!a.alive)continue;
        finalAgents++;
        finalPop+=std::max(1,a.units);
    }
    out.finalAgents=finalAgents;
    out.finalPopulation=finalPop;
    if(sampleN>0){
        out.meanPopulation=popSum/sampleN;
        out.meanPredPopulation=predPopSum/sampleN;
        out.meanHunger=hungerSum/sampleN;
        out.meanEnergy=energySum/sampleN;
        out.meanStamina=staminaSum/sampleN;
    }

    float heatMax=0.0f;
    for(float v:out.heat)heatMax=std::max(heatMax,v);
    if(heatMax>1e-6f)for(float& v:out.heat)v/=heatMax;

    float detectScore=bandScore((float)out.detectRate,0.18f,0.60f,0.03f,0.90f);
    float killScore=bandScore((float)out.killRate,0.03f,0.22f,0.0f,0.40f);
    float condScore=(bandScore((float)out.meanEnergy,0.35f,0.90f,0.08f,1.0f)
                    +bandScore((float)out.meanHunger,0.12f,0.78f,0.0f,1.0f)
                    +bandScore((float)out.meanStamina,0.28f,0.95f,0.03f,1.0f))/3.0f;
    float popDrift=out.meanPopulation>1e-5?fabs((float)out.finalPopulation-(float)out.meanPopulation)/(float)out.meanPopulation:0.0f;
    float popScore=fc(1.0f-popDrift/0.35f,0.0f,1.0f);
    out.realism=fc(0.28f*detectScore+0.24f*killScore+0.28f*condScore+0.20f*popScore,0.0f,1.0f);
    return out;
}

static bool exportComparisonCsv(const std::string& path,const CompareRunSummary& a,const CompareRunSummary& b,float periodSec){
    fs::path p(path);
    if(p.has_parent_path()){
        std::error_code ec;
        fs::create_directories(p.parent_path(),ec);
    }
    std::ofstream out(path,std::ios::out|std::ios::trunc);
    if(!out.good())return false;
    auto writeMetric=[&](const std::string& m,double av,double bv){
        out<<"metric,"<<m<<","<<av<<","<<bv<<","<<(bv-av)<<"\n";
    };
    out<<"section,key,a,b,diff\n";
    out<<"meta,place,"<<TelemetryCsvExporter::esc(a.place)<<","<<TelemetryCsvExporter::esc(b.place)<<",\n";
    out<<"meta,period_sec,"<<periodSec<<","<<periodSec<<",0\n";
    writeMetric("species_count",a.speciesCount,b.speciesCount);
    writeMetric("predator_species",a.predatorSpecies,b.predatorSpecies);
    writeMetric("prey_species",a.preySpecies,b.preySpecies);
    writeMetric("final_population",a.finalPopulation,b.finalPopulation);
    writeMetric("mean_population",a.meanPopulation,b.meanPopulation);
    writeMetric("mean_pred_population",a.meanPredPopulation,b.meanPredPopulation);
    writeMetric("detect_rate",a.detectRate,b.detectRate);
    writeMetric("kill_rate",a.killRate,b.killRate);
    writeMetric("pred_kills",a.predKills,b.predKills);
    writeMetric("realism_score",a.realism,b.realism);
    writeMetric("births",a.births,b.births);
    writeMetric("deaths",a.deaths,b.deaths);
    writeMetric("terrain_water",a.terrain.water,b.terrain.water);
    writeMetric("terrain_forest",a.terrain.forest,b.terrain.forest);
    writeMetric("terrain_grass",a.terrain.grass,b.terrain.grass);
    writeMetric("env_productivity",a.env.productivity,b.env.productivity);
    writeMetric("env_temp_c",a.env.weather.tempC,b.env.weather.tempC);
    int n=std::min((int)a.heat.size(),(int)b.heat.size());
    for(int i=0;i<n;i++){
        int r=i/a.heatN,c=i%a.heatN;
        out<<"heatmap,"<<r<<"_"<<c<<","<<a.heat[(size_t)i]<<","<<b.heat[(size_t)i]<<","<<(b.heat[(size_t)i]-a.heat[(size_t)i])<<"\n";
    }
    return true;
}

static bool exportComparisonPdfV2(const std::string& path,const CompareRunSummary& a,const CompareRunSummary& b,float periodSec){
    PdfCanvas pdf(900.0f,620.0f);
    auto f1=[](double v){
        std::ostringstream os;
        os<<std::fixed<<std::setprecision(1)<<v;
        return os.str();
    };
    auto f2=[](double v){
        std::ostringstream os;
        os<<std::fixed<<std::setprecision(2)<<v;
        return os.str();
    };
    auto pct=[](double v){
        std::ostringstream os;
        os<<std::fixed<<std::setprecision(1)<<(v*100.0);
        return os.str();
    };

    pdf.fillRect(0,0,pdf.w,pdf.h,1.0f,1.0f,1.0f);
    pdf.fillRect(18,18,pdf.w-36,36,0.10f,0.26f,0.15f);
    pdf.text(28,28,16,"Comparison Report v2",0.96f,0.98f,0.94f);
    pdf.text(596,28,10,"Period: "+f1(periodSec)+" sec",0.90f,0.95f,0.90f);

    pdf.fillRect(24,70,418,256,0.95f,0.97f,0.95f);
    pdf.strokeRect(24,70,418,256,0.8f,0.28f,0.36f,0.30f);
    pdf.text(34,84,12,"Key Metrics (A top / B bottom)");
    struct M{const char* n;double av,bv;};
    std::array<M,8> ms{{
        {"Species",(double)a.speciesCount,(double)b.speciesCount},
        {"Predator species",(double)a.predatorSpecies,(double)b.predatorSpecies},
        {"Mean population",a.meanPopulation,b.meanPopulation},
        {"Pred kills",a.predKills,b.predKills},
        {"Detect rate %",a.detectRate*100.0,b.detectRate*100.0},
        {"Kill rate %",a.killRate*100.0,b.killRate*100.0},
        {"Realism %",a.realism*100.0,b.realism*100.0},
        {"Births",a.births,b.births}
    }};
    float y=106.0f;
    for(const auto& m:ms){
        float mmax=(float)std::max(1e-6,std::max(fabs(m.av),fabs(m.bv)));
        float bwA=240.0f*fc((float)(fabs(m.av)/mmax),0.0f,1.0f);
        float bwB=240.0f*fc((float)(fabs(m.bv)/mmax),0.0f,1.0f);
        pdf.text(34,y-2,9,m.n);
        pdf.fillRect(146,y,242,7,0.93f,0.95f,0.93f);
        pdf.fillRect(146,y,bwA,3.2f,0.24f,0.68f,0.32f);
        pdf.fillRect(146,y+3.8f,bwB,3.2f,0.84f,0.50f,0.22f);
        pdf.strokeRect(146,y,242,7,0.4f,0.35f,0.40f,0.35f);
        std::ostringstream lbl;
        lbl<<"A "<<f2(m.av)<<"  B "<<f2(m.bv)<<"  d "<<f2(m.bv-m.av);
        pdf.text(392,y-2,8,lbl.str());
        y+=26.0f;
    }

    pdf.fillRect(24,338,418,258,0.95f,0.97f,0.95f);
    pdf.strokeRect(24,338,418,258,0.8f,0.28f,0.36f,0.30f);
    pdf.text(34,352,12,"Environment + Terrain");
    pdf.text(34,372,10,"A: "+asciiClip(a.place,44));
    pdf.text(34,388,10,"B: "+asciiClip(b.place,44));
    pdf.text(34,410,9,"Mean pop A/B: "+f1(a.meanPopulation)+" / "+f1(b.meanPopulation));
    pdf.text(34,426,9,"Pred pop A/B: "+f1(a.meanPredPopulation)+" / "+f1(b.meanPredPopulation));
    pdf.text(34,442,9,"Realism A/B: "+pct(a.realism)+"% / "+pct(b.realism)+"%");
    pdf.text(34,458,9,"Water A/B: "+f2(a.terrain.water)+" / "+f2(b.terrain.water));
    pdf.text(34,474,9,"Forest A/B: "+f2(a.terrain.forest)+" / "+f2(b.terrain.forest));
    pdf.text(34,490,9,"Grass A/B: "+f2(a.terrain.grass)+" / "+f2(b.terrain.grass));
    pdf.text(34,506,9,"Productivity A/B: "+f2(a.env.productivity)+" / "+f2(b.env.productivity));
    pdf.text(34,522,9,"Temp C A/B: "+f2(a.env.weather.tempC)+" / "+f2(b.env.weather.tempC));
    pdf.text(34,538,9,"Wind m/s A/B: "+f2(a.env.weather.windMs)+" / "+f2(b.env.weather.windMs));

    float mapBox=186.0f;
    float mx=470.0f,my=118.0f;
    pdf.text(mx,84,12,"Activity Maps");
    pdfDrawHeatmap(pdf,mx,my,mapBox,a.heat,a.heatN);
    pdfDrawHeatmap(pdf,mx+208.0f,my,mapBox,b.heat,b.heatN);
    pdf.text(mx,my+mapBox+8.0f,9,asciiClip(a.place,30));
    pdf.text(mx+208.0f,my+mapBox+8.0f,9,asciiClip(b.place,30));

    pdf.fillRect(470,338,406,258,0.95f,0.97f,0.95f);
    pdf.strokeRect(470,338,406,258,0.8f,0.28f,0.36f,0.30f);
    pdf.text(482,352,12,"Outcome Snapshot");
    pdf.text(482,372,10,"Final pop A/B: "+std::to_string(a.finalPopulation)+" / "+std::to_string(b.finalPopulation));
    pdf.text(482,388,10,"Final agents A/B: "+std::to_string(a.finalAgents)+" / "+std::to_string(b.finalAgents));
    pdf.text(482,404,10,"Deaths A/B: "+f1(a.deaths)+" / "+f1(b.deaths));
    pdf.text(482,420,10,"Pred kills A/B: "+f1(a.predKills)+" / "+f1(b.predKills));
    pdf.text(482,444,9,"Interpretation:");
    if(b.realism>a.realism+0.02)pdf.text(482,458,9,"B scored higher realism in this period.");
    else if(a.realism>b.realism+0.02)pdf.text(482,458,9,"A scored higher realism in this period.");
    else pdf.text(482,458,9,"Realism score is close between both runs.");

    return writePdfPage(path,pdf.w,pdf.h,pdf.str());
}

static CompareSetupResult runCompareSetupGUI(GLFWwindow* win,const CliOptions& cli){
    CompareSetupResult out;
    std::string placeA=trimCopy(cli.place);
    if(placeA.empty())placeA="Central Park, New York";
    std::string placeB="Yellowstone National Park";
    float halfDeg=cli.halfDeg;
    float periodSec=cli.maxSimSeconds>1.0f?cli.maxSimSeconds:900.0f;
    int active=0; // 0=A, 1=B

    TextRenderer tr;tr.init();
    RectRenderer rr;rr.init();
    CompareInputCtx ctx{&placeA,&placeB,&active};
    void* prevPtr=glfwGetWindowUserPointer(win);
    GLFWcharfun prevCb=glfwSetCharCallback(win,compareSetupCharCallback);
    glfwSetWindowUserPointer(win,&ctx);
    auto finishInput=[&](){
        glfwSetWindowUserPointer(win,prevPtr);
        glfwSetCharCallback(win,prevCb);
    };
    std::vector<GeocodeCandidate> candsA=geocodeCandidates(placeA,6);
    std::vector<GeocodeCandidate> candsB=geocodeCandidates(placeB,6);
    int selA=candsA.empty()?-1:0;
    int selB=candsB.empty()?-1:0;
    bool dirtyA=false,dirtyB=false;
    using UIClock=std::chrono::steady_clock;
    auto lastEditA=UIClock::now();
    auto lastEditB=UIClock::now();
    std::string prevA=placeA,prevB=placeB;
    auto searchField=[&](int which){
        if(which==0){
            candsA=geocodeCandidates(placeA,6);
            selA=candsA.empty()?-1:0;
            dirtyA=false;
        }else{
            candsB=geocodeCandidates(placeB,6);
            selB=candsB.empty()?-1:0;
            dirtyB=false;
        }
    };
    auto keyOnce=[&](int key,bool& prev){
        bool cur=glfwGetKey(win,key)==GLFW_PRESS;
        bool fire=cur&&!prev;
        prev=cur;
        return fire;
    };
    bool pEsc=false,pTab=false,pBack=false,pEnter=false,pEnterKP=false,pF10=false,pUp=false,pDown=false,pLB=false,pRB=false,pMinus=false,pEq=false,pR=false,pF5=false;
    bool pMouseL=false;
    std::string status="Type location names. Suggestions appear below each field.";
    while(!glfwWindowShouldClose(win)){
        glfwPollEvents();
        if(placeA!=prevA){dirtyA=true;lastEditA=UIClock::now();prevA=placeA;}
        if(placeB!=prevB){dirtyB=true;lastEditB=UIClock::now();prevB=placeB;}

        if(keyOnce(GLFW_KEY_ESCAPE,pEsc)){finishInput();return out;}
        if(keyOnce(GLFW_KEY_TAB,pTab))active=(active+1)%2;
        if(keyOnce(GLFW_KEY_BACKSPACE,pBack)){
            std::string& t=active==0?placeA:placeB;
            if(!t.empty()){
                t.pop_back();
                if(active==0){dirtyA=true;lastEditA=UIClock::now();}
                else{dirtyB=true;lastEditB=UIClock::now();}
            }
        }
        if(keyOnce(GLFW_KEY_R,pR)||keyOnce(GLFW_KEY_F5,pF5))searchField(active);
        if(keyOnce(GLFW_KEY_UP,pUp)){
            if(active==0&&!candsA.empty())selA=(selA-1+(int)candsA.size())%(int)candsA.size();
            if(active==1&&!candsB.empty())selB=(selB-1+(int)candsB.size())%(int)candsB.size();
        }
        if(keyOnce(GLFW_KEY_DOWN,pDown)){
            if(active==0&&!candsA.empty())selA=(selA+1)%(int)candsA.size();
            if(active==1&&!candsB.empty())selB=(selB+1)%(int)candsB.size();
        }
        if(keyOnce(GLFW_KEY_MINUS,pMinus))periodSec=fc(periodSec-60.0f,120.0f,7200.0f);
        if(keyOnce(GLFW_KEY_EQUAL,pEq))periodSec=fc(periodSec+60.0f,120.0f,7200.0f);
        if(keyOnce(GLFW_KEY_LEFT_BRACKET,pLB))halfDeg=fc(halfDeg*0.88f,0.01f,0.5f);
        if(keyOnce(GLFW_KEY_RIGHT_BRACKET,pRB))halfDeg=fc(halfDeg*1.12f,0.01f,0.5f);
        bool launchHit=keyOnce(GLFW_KEY_F10,pF10);
        bool enterHit=keyOnce(GLFW_KEY_ENTER,pEnter)||keyOnce(GLFW_KEY_KP_ENTER,pEnterKP);

        if(dirtyA&&std::chrono::duration<float>(UIClock::now()-lastEditA).count()>0.28f)searchField(0);
        if(dirtyB&&std::chrono::duration<float>(UIClock::now()-lastEditB).count()>0.28f)searchField(1);
        if(enterHit){
            if(active==0&&dirtyA)searchField(0);
            else if(active==1&&dirtyB)searchField(1);
            else if(active==0&&selA>=0&&selA<(int)candsA.size()){
                placeA=candsA[(size_t)selA].displayName;
                prevA=placeA;dirtyA=false;
                status="Location A candidate selected.";
            }else if(active==1&&selB>=0&&selB<(int)candsB.size()){
                placeB=candsB[(size_t)selB].displayName;
                prevB=placeB;dirtyB=false;
                status="Location B candidate selected.";
            }
        }

        int sw=0,sh=0;glfwGetFramebufferSize(win,&sw,&sh);
        float ui=uiScaleFromViewport(sw,sh);
        float textScale=fc(ui*1.08f,1.0f,1.75f);
        tr.setScale(textScale);
        glViewport(0,0,sw,sh);
        glClearColor(0.045f,0.08f,0.07f,1.0f);
        glClear(GL_COLOR_BUFFER_BIT);
        float panelW=std::min(1220.0f*ui,std::max(340.0f,sw-48.0f*ui));
        float panelX=(sw-panelW)*0.5f;
        float panelY=34.0f*ui;
        float panelH=sh-panelY*2.0f;
        float fieldH=30.0f*ui;
        float fx0=panelX+24.0f*ui,fx1=panelX+panelW-24.0f*ui;
        float yA=panelY+84.0f*ui;
        float rowH=22.0f*ui;
        float runW=186.0f*ui,runH=30.0f*ui;
        float runX=panelX+panelW-runW-24.0f*ui,runY=panelY+panelH-runH-16.0f*ui;
        int rowsAmax=std::min(3,(int)candsA.size());
        int rowsBmax=std::min(3,(int)candsB.size());
        int rowsA=rowsAmax;
        int rowsB=rowsBmax;
        float listAY=0.0f,yB=0.0f,listBY=0.0f;
        bool fit=false;
        for(int ra=rowsAmax;ra>=0&&!fit;--ra){
            for(int rb=rowsBmax;rb>=0;--rb){
                float la=yA+fieldH+8.0f*ui;
                float yb=la+ra*rowH+30.0f*ui;
                float lb=yb+fieldH+8.0f*ui;
                float contentBottom=lb+rb*rowH+96.0f*ui;
                if(contentBottom<=runY-8.0f*ui){
                    rowsA=ra;rowsB=rb;
                    listAY=la;yB=yb;listBY=lb;
                    fit=true;
                    break;
                }
            }
        }
        if(!fit){
            rowsA=0;rowsB=0;
            listAY=yA+fieldH+8.0f*ui;
            yB=listAY+30.0f*ui;
            listBY=yB+fieldH+8.0f*ui;
        }
        double mx=0.0,my=0.0;
        glfwGetCursorPos(win,&mx,&my);
        bool mCur=glfwGetMouseButton(win,GLFW_MOUSE_BUTTON_LEFT)==GLFW_PRESS;
        bool mClick=mCur&&!pMouseL;
        pMouseL=mCur;
        auto inRect=[&](double x,double y,float rx,float ry,float rw,float rh){
            return x>=rx&&x<=rx+rw&&y>=ry&&y<=ry+rh;
        };
        if(mClick&&inRect(mx,my,fx0,yA,fx1-fx0,fieldH))active=0;
        if(mClick&&inRect(mx,my,fx0,yB,fx1-fx0,fieldH))active=1;
        if(mClick&&inRect(mx,my,fx0,listAY,fx1-fx0,rowH*rowsA)){
            active=0;
            int i=(int)((my-listAY)/rowH);
            if(i>=0&&i<rowsA){
                selA=i;
                placeA=candsA[(size_t)i].displayName;
                prevA=placeA;dirtyA=false;
            }
        }
        if(mClick&&inRect(mx,my,fx0,listBY,fx1-fx0,rowH*rowsB)){
            active=1;
            int i=(int)((my-listBY)/rowH);
            if(i>=0&&i<rowsB){
                selB=i;
                placeB=candsB[(size_t)i].displayName;
                prevB=placeB;dirtyB=false;
            }
        }
        if(mClick&&inRect(mx,my,runX,runY,runW,runH))launchHit=true;
        bool canRun=!trimCopy(placeA).empty()&&!trimCopy(placeB).empty();
        if(launchHit){
            if(!canRun){
                status="Both location fields are required.";
            }else{
                out.launched=true;
                out.placeA=trimCopy(placeA);
                out.placeB=trimCopy(placeB);
                out.halfDeg=halfDeg;
                out.periodSec=periodSec;
                finishInput();
                return out;
            }
        }

        rr.clear();
        rr.addRect(panelX,panelY,panelX+panelW,panelY+panelH,(float)sw,(float)sh,0.08f,0.11f,0.09f,0.93f);
        rr.addRect(panelX,panelY,panelX+panelW,panelY+30.0f*ui,(float)sw,(float)sh,0.10f,0.26f,0.15f,1.0f);
        rr.addRect(fx0,yA,fx1,yA+fieldH,(float)sw,(float)sh,active==0?0.20f:0.14f,active==0?0.24f:0.17f,0.16f,0.96f);
        rr.addRect(fx0,yB,fx1,yB+fieldH,(float)sw,(float)sh,active==1?0.20f:0.14f,active==1?0.24f:0.17f,0.16f,0.96f);
        for(int i=0;i<rowsA;i++){
            float y0=listAY+i*rowH;
            bool hi=(i==selA&&active==0);
            rr.addRect(fx0,y0,fx1,y0+rowH-1,(float)sw,(float)sh,hi?0.22f:0.12f,hi?0.27f:0.15f,0.14f,0.94f);
        }
        for(int i=0;i<rowsB;i++){
            float y0=listBY+i*rowH;
            bool hi=(i==selB&&active==1);
            rr.addRect(fx0,y0,fx1,y0+rowH-1,(float)sw,(float)sh,hi?0.22f:0.12f,hi?0.27f:0.15f,0.14f,0.94f);
        }
        rr.addRect(runX,runY,runX+runW,runY+runH,(float)sw,(float)sh,
                   canRun?0.20f:0.14f,canRun?0.52f:0.20f,canRun?0.24f:0.16f,0.98f);
        rr.draw();

        tr.clear();
        tr.addStr("COMPARE PANEL",panelX+8.0f*ui,panelY+8.0f*ui,(float)sw,(float)sh,1,1,1,1.8f);
        tr.addStr("Location A",fx0,yA-18.0f*ui,(float)sw,(float)sh,0.86f,0.90f,0.84f,1.2f);
        tr.addStr("Location B",fx0,yB-18.0f*ui,(float)sw,(float)sh,0.86f,0.90f,0.84f,1.2f);
        tr.addStr(asciiClip(placeA+(active==0?"_":""),110),fx0+6.0f*ui,yA+7.0f*ui,(float)sw,(float)sh,0.97f,0.97f,0.93f,1.28f);
        tr.addStr(asciiClip(placeB+(active==1?"_":""),110),fx0+6.0f*ui,yB+7.0f*ui,(float)sw,(float)sh,0.97f,0.97f,0.93f,1.28f);
        for(int i=0;i<rowsA;i++){
            std::string line=std::to_string(i+1)+". "+asciiClip(candsA[(size_t)i].displayName,90);
            tr.addStr(line,fx0+6.0f*ui,listAY+i*rowH+4.0f*ui,(float)sw,(float)sh,
                      (i==selA&&active==0)?0.98f:0.84f,(i==selA&&active==0)?0.98f:0.88f,(i==selA&&active==0)?0.92f:0.80f,1.0f);
        }
        for(int i=0;i<rowsB;i++){
            std::string line=std::to_string(i+1)+". "+asciiClip(candsB[(size_t)i].displayName,90);
            tr.addStr(line,fx0+6.0f*ui,listBY+i*rowH+4.0f*ui,(float)sw,(float)sh,
                      (i==selB&&active==1)?0.98f:0.84f,(i==selB&&active==1)?0.98f:0.88f,(i==selB&&active==1)?0.92f:0.80f,1.0f);
        }
        std::ostringstream os;
        os<<std::fixed<<std::setprecision(0)
          <<"Period -/+: "<<periodSec<<" sec    Area [ ]: "<<std::setprecision(3)<<halfDeg<<" deg";
        tr.addStr(asciiClip(os.str(),110),fx0,listBY+rowsB*rowH+30.0f*ui,(float)sw,(float)sh,0.78f,0.86f,0.80f,1.25f);
        tr.addStr("Type to search. Suggestions auto-refresh; ENTER picks highlighted result.",fx0,listBY+rowsB*rowH+54.0f*ui,(float)sw,(float)sh,0.74f,0.82f,0.76f,1.12f);
        tr.addStr("Runs A then B sequentially and opens comparison charts.",fx0,listBY+rowsB*rowH+74.0f*ui,(float)sw,(float)sh,0.74f,0.82f,0.76f,1.12f);
        tr.addStr(asciiClip(status,112),fx0,listBY+rowsB*rowH+94.0f*ui,(float)sw,(float)sh,0.94f,0.86f,0.30f,1.15f);
        tr.addStr("RUN COMPARE (F10)",runX+18.0f*ui,runY+8.0f*ui,(float)sw,(float)sh,0.95f,0.98f,0.92f,1.08f);
        tr.addStr("TAB switch fields   R/F5 refresh field   ESC back",panelX+24.0f*ui,panelY+panelH-26.0f*ui,(float)sw,(float)sh,0.72f,0.72f,0.72f,1.2f);
        tr.draw();
        glfwSwapBuffers(win);
    }
    finishInput();
    return out;
}

static void runCompareResultsGUI(GLFWwindow* win,const CompareRunSummary& a,const CompareRunSummary& b,float periodSec){
    TextRenderer tr;tr.init();
    RectRenderer rr;rr.init();
    bool pEsc=false,pEnter=false,pEnterKP=false,pE=false,pC=false,pP=false,pMouseL=false;
    bool exportMenuOpen=false;
    std::string status="E opens export menu. ENTER/ESC closes comparison.";
    auto heatColor=[](float v){
        v=fc(v,0.0f,1.0f);
        float r=fl(0.06f,0.92f,powf(v,0.85f));
        float g=fl(0.14f,0.72f,powf(v,0.70f));
        float b=fl(0.20f,0.22f,powf(v,0.50f));
        return std::array<float,3>{r,g,b};
    };
    while(!glfwWindowShouldClose(win)){
        glfwPollEvents();
        auto keyOnce=[&](int key,bool& prev){
            bool cur=glfwGetKey(win,key)==GLFW_PRESS;
            bool fire=cur&&!prev;
            prev=cur;
            return fire;
        };
        bool escHit=keyOnce(GLFW_KEY_ESCAPE,pEsc);
        bool enterHit=keyOnce(GLFW_KEY_ENTER,pEnter)||keyOnce(GLFW_KEY_KP_ENTER,pEnterKP);
        if(escHit||enterHit){
            if(exportMenuOpen)exportMenuOpen=false;
            else break;
        }
        int sw=0,sh=0;glfwGetFramebufferSize(win,&sw,&sh);
        float ui=uiScaleFromViewport(sw,sh);
        tr.setScale(fc(ui*1.08f,1.0f,1.85f));
        glViewport(0,0,sw,sh);
        glClearColor(0.045f,0.08f,0.07f,1.0f);
        glClear(GL_COLOR_BUFFER_BIT);
        float margin=14.0f*ui;
        float panelW=std::max(440.0f,sw-margin*2.0f);
        float panelX=(sw-panelW)*0.5f;
        float panelY=margin;
        float panelH=std::max(280.0f,sh-margin*2.0f);
        float topBarH=30.0f*ui;
        float btnW=140.0f*ui,btnH=24.0f*ui;
        float exportX=panelX+panelW-btnW-16.0f*ui,exportY=panelY+5.0f*ui;
        double mx=0.0,my=0.0;
        glfwGetCursorPos(win,&mx,&my);
        bool mCur=glfwGetMouseButton(win,GLFW_MOUSE_BUTTON_LEFT)==GLFW_PRESS;
        bool mClick=mCur&&!pMouseL;
        pMouseL=mCur;
        auto inRect=[&](double x,double y,float rx,float ry,float rw,float rh){
            return x>=rx&&x<=rx+rw&&y>=ry&&y<=ry+rh;
        };
        bool exportHot=inRect(mx,my,exportX,exportY,btnW,btnH);
        float menuW=178.0f*ui;
        float rowH=22.0f*ui;
        float pad=4.0f*ui;
        float menuH=pad*2.0f+rowH*2.0f;
        float menuX=fc(exportX+btnW-menuW,panelX+8.0f*ui,panelX+panelW-menuW-8.0f*ui);
        float menuY=exportY+btnH+6.0f*ui;
        if(menuY+menuH>panelY+panelH-8.0f*ui)menuY=std::max(panelY+topBarH+4.0f*ui,exportY-menuH-6.0f*ui);
        bool menuHot=inRect(mx,my,menuX,menuY,menuW,menuH);
        bool csvHot=inRect(mx,my,menuX+pad,menuY+pad,menuW-pad*2.0f,rowH);
        bool pdfHot=inRect(mx,my,menuX+pad,menuY+pad+rowH,menuW-pad*2.0f,rowH);

        bool toggleMenu=(keyOnce(GLFW_KEY_E,pE))||(mClick&&exportHot);
        if(toggleMenu)exportMenuOpen=!exportMenuOpen;
        if(exportMenuOpen&&mClick&&!exportHot&&!menuHot)exportMenuOpen=false;
        bool csvPick=exportMenuOpen&&((keyOnce(GLFW_KEY_C,pC))||(mClick&&csvHot));
        bool pdfPick=exportMenuOpen&&((keyOnce(GLFW_KEY_P,pP))||(mClick&&pdfHot));
        if(csvPick){
            exportMenuOpen=false;
            auto picked=promptCsvSavePath();
            std::string path=picked?*picked:defaultExportPath("compare","csv");
            if(exportComparisonCsv(path,a,b,periodSec))status="Exported comparison CSV: "+path;
            else status="Export failed.";
        }
        if(pdfPick){
            exportMenuOpen=false;
            auto picked=promptPdfSavePath();
            std::string path=picked?*picked:defaultExportPath("compare","pdf");
            if(exportComparisonPdfV2(path,a,b,periodSec))status="Exported comparison PDF: "+path;
            else status="Export failed.";
        }

        rr.clear();
        rr.addRect(panelX,panelY,panelX+panelW,panelY+panelH,(float)sw,(float)sh,0.08f,0.11f,0.09f,0.93f);
        rr.addRect(panelX,panelY,panelX+panelW,panelY+topBarH,(float)sw,(float)sh,0.10f,0.26f,0.15f,1.0f);
        rr.addRect(exportX,exportY,exportX+btnW,exportY+btnH,(float)sw,(float)sh,
                   exportHot?0.22f:0.14f,exportHot?0.52f:0.30f,exportHot?0.24f:0.18f,0.98f);
        if(exportMenuOpen){
            rr.addRect(menuX,menuY,menuX+menuW,menuY+menuH,(float)sw,(float)sh,0.07f,0.10f,0.08f,0.96f);
            rr.addRect(menuX+pad,menuY+pad,menuX+menuW-pad,menuY+pad+rowH,(float)sw,(float)sh,
                       csvHot?0.20f:0.13f,csvHot?0.36f:0.20f,csvHot?0.22f:0.15f,0.98f);
            rr.addRect(menuX+pad,menuY+pad+rowH,menuX+menuW-pad,menuY+pad+rowH*2.0f,(float)sw,(float)sh,
                       pdfHot?0.20f:0.13f,pdfHot?0.36f:0.20f,pdfHot?0.22f:0.15f,0.98f);
        }
        rr.draw();

        float statusBandH=26.0f*ui;
        float contentBottom=panelY+panelH-statusBandH;
        float innerX=panelX+22.0f*ui;
        float innerY=panelY+topBarH+16.0f*ui;
        float innerW=panelW-44.0f*ui;
        float innerH=std::max(120.0f*ui,contentBottom-innerY-6.0f*ui);
        float chartW=fc(innerW*0.40f,300.0f*ui,520.0f*ui);
        float mapGap=16.0f*ui;
        float mapRegionX=innerX+chartW+20.0f*ui;
        float mapRegionW=innerX+innerW-mapRegionX;
        float minMapSize=96.0f*ui;
        float minMapRegion=minMapSize*2.0f+mapGap;
        if(mapRegionW<minMapRegion){
            chartW=std::max(180.0f*ui,innerW-minMapRegion-12.0f*ui);
            mapRegionX=innerX+chartW+18.0f*ui;
            mapRegionW=innerX+innerW-mapRegionX;
        }
        float mapLabelH=6.0f*ui;
        float mapCaptionH=18.0f*ui;
        float mapAvailH=std::max(76.0f*ui,innerH-mapLabelH-mapCaptionH-8.0f*ui);
        float mapSize=std::min((mapRegionW-mapGap)*0.5f,mapAvailH);
        mapSize=std::max(minMapSize,mapSize);
        if(mapSize*2.0f+mapGap>mapRegionW)mapSize=std::max(72.0f*ui,(mapRegionW-mapGap)*0.5f);
        if(mapSize>mapAvailH)mapSize=mapAvailH;
        float hx=mapRegionX;
        float hy=innerY+mapLabelH+std::max(0.0f,(mapAvailH-mapSize)*0.5f);
        float hx2=hx+mapSize+mapGap;
        float metricStep=std::max(20.0f*ui,std::min(38.0f*ui,(innerH-16.0f*ui)/6.2f));
        float metricBarH=std::max(10.0f*ui,std::min(18.0f*ui,metricStep*0.52f));

        auto drawMetric=[&](float x,float y,const std::string& label,double av,double bv){
            float w=chartW-8.0f*ui,h=metricBarH;
            float mxv=(float)std::max(1e-6,std::max(fabs(av),fabs(bv)));
            float aw=fc((float)(fabs(av)/mxv),0.0f,1.0f)*w;
            float bw=fc((float)(fabs(bv)/mxv),0.0f,1.0f)*w;
            rr.clear();
            rr.addRect(x,y,x+w,y+h,(float)sw,(float)sh,0.12f,0.14f,0.12f,0.95f);
            rr.addRect(x,y,x+aw,y+h*0.48f,(float)sw,(float)sh,0.26f,0.72f,0.36f,0.98f);
            rr.addRect(x,y+h*0.52f,x+bw,y+h,(float)sw,(float)sh,0.82f,0.50f,0.22f,0.98f);
            rr.draw();
            tr.clear();
            std::ostringstream os;
            os<<label<<"   A "<<std::fixed<<std::setprecision(2)<<av<<"   B "<<bv<<"   d "<<(bv-av);
            tr.addStr(asciiClip(os.str(),78),x,y-14.0f*ui,(float)sw,(float)sh,0.86f,0.90f,0.84f,1.05f);
            tr.draw();
        };

        float chartX=innerX,chartY=innerY+12.0f*ui;
        drawMetric(chartX,chartY+0.0f*metricStep,"Species",a.speciesCount,b.speciesCount);
        drawMetric(chartX,chartY+1.0f*metricStep,"Predator species",a.predatorSpecies,b.predatorSpecies);
        drawMetric(chartX,chartY+2.0f*metricStep,"Mean population",a.meanPopulation,b.meanPopulation);
        drawMetric(chartX,chartY+3.0f*metricStep,"Pred kills",a.predKills,b.predKills);
        drawMetric(chartX,chartY+4.0f*metricStep,"Detect rate",a.detectRate*100.0,b.detectRate*100.0);
        drawMetric(chartX,chartY+5.0f*metricStep,"Realism %",a.realism*100.0,b.realism*100.0);

        auto drawHeat=[&](float x,float y,float box,const CompareRunSummary& s){
            float cs=box/std::max(1,s.heatN);
            rr.clear();
            rr.addRect(x-2,y-2,x+box+2,y+box+2,(float)sw,(float)sh,0.08f,0.10f,0.08f,0.95f);
            rr.draw();
            rr.clear();
            for(int r=0;r<s.heatN;r++)for(int c=0;c<s.heatN;c++){
                float v=s.heat[(size_t)r*s.heatN+(size_t)c];
                auto col=heatColor(v);
                float x0=x+c*cs,y0=y+r*cs;
                rr.addRect(x0,y0,x0+cs+0.2f,y0+cs+0.2f,(float)sw,(float)sh,col[0],col[1],col[2],0.98f);
            }
            rr.draw();
        };
        drawHeat(hx,hy,mapSize,a);
        drawHeat(hx2,hy,mapSize,b);

        tr.clear();
        tr.addStr("COMPARE RESULTS",panelX+8.0f*ui,panelY+8.0f*ui,(float)sw,(float)sh,1,1,1,1.7f);
        std::ostringstream hdr;
        hdr<<"A: "<<asciiClip(a.place,34)<<"    B: "<<asciiClip(b.place,34)<<"    period "<<(int)periodSec<<"s";
        tr.addStr(asciiClip(hdr.str(),120),panelX+22.0f*ui,panelY+44.0f*ui,(float)sw,(float)sh,0.90f,0.95f,0.88f,1.15f);
        tr.addStr(asciiClip(a.place,42),hx,hy+mapSize+6.0f*ui,(float)sw,(float)sh,0.78f,0.88f,0.82f,0.98f);
        tr.addStr(asciiClip(b.place,42),hx2,hy+mapSize+6.0f*ui,(float)sw,(float)sh,0.78f,0.88f,0.82f,0.98f);
        tr.addStr("EXPORT MENU (E)",exportX+8.0f*ui,exportY+6.0f*ui,(float)sw,(float)sh,0.95f,0.98f,0.92f,1.02f);
        if(exportMenuOpen){
            tr.addStr("C  Export CSV",menuX+10.0f*ui,menuY+7.0f*ui,(float)sw,(float)sh,0.94f,0.96f,0.90f,0.96f);
            tr.addStr("P  Export PDF",menuX+10.0f*ui,menuY+7.0f*ui+rowH,(float)sw,(float)sh,0.94f,0.96f,0.90f,0.96f);
        }
        tr.addStr(asciiClip(status,130),panelX+22.0f*ui,contentBottom+4.0f*ui,(float)sw,(float)sh,0.94f,0.86f,0.30f,1.1f);
        tr.draw();
        glfwSwapBuffers(win);
    }
}

static void runCompareWorkflow(GLFWwindow* win,const CliOptions& cli){
    CompareSetupResult setup=runCompareSetupGUI(win,cli);
    if(!setup.launched)return;
    TextRenderer tr;tr.init();
    RectRenderer rr;rr.init();
    auto drawLoad=[&](const std::string& title,const std::string& detail,float progress){
        int sw=0,sh=0;glfwGetFramebufferSize(win,&sw,&sh);
        float ui=uiScaleFromViewport(sw,sh);
        tr.setScale(fc(ui*1.08f,1.0f,1.7f));
        glViewport(0,0,sw,sh);
        glClearColor(0.05f,0.09f,0.08f,1.0f);
        glClear(GL_COLOR_BUFFER_BIT);
        float panelW=std::min(860.0f*ui,std::max(340.0f,sw-80.0f*ui));
        float panelH=136.0f*ui;
        float x=(sw-panelW)*0.5f;
        float y=(sh-panelH)*0.5f;
        rr.clear();
        rr.addRect(x,y,x+panelW,y+panelH,(float)sw,(float)sh,0.08f,0.11f,0.09f,0.94f);
        rr.addRect(x,y,x+panelW,y+24.0f*ui,(float)sw,(float)sh,0.08f,0.30f,0.16f,1.0f);
        rr.addRect(x+18.0f*ui,y+94.0f*ui,x+panelW-18.0f*ui,y+110.0f*ui,(float)sw,(float)sh,0.14f,0.18f,0.16f,0.95f);
        rr.addRect(x+18.0f*ui,y+94.0f*ui,x+18.0f*ui+(panelW-36.0f*ui)*fc(progress,0.0f,1.0f),y+110.0f*ui,(float)sw,(float)sh,0.22f,0.66f,0.34f,1.0f);
        rr.draw();
        tr.clear();
        tr.addStr("COMPARE RUN",x+8.0f*ui,y+5.0f*ui,(float)sw,(float)sh,1,1,1,1.5f);
        tr.addStr(asciiClip(title,90),x+20.0f*ui,y+42.0f*ui,(float)sw,(float)sh,0.95f,0.95f,0.90f,1.55f);
        tr.addStr(asciiClip(detail,95),x+20.0f*ui,y+68.0f*ui,(float)sw,(float)sh,0.78f,0.86f,0.80f,1.30f);
        tr.draw();
        glfwSwapBuffers(win);
    };

    glfwPollEvents();
    drawLoad("Preparing location A",setup.placeA,0.08f);
    LaunchResult la;
    if(!prepareLaunchFromPlace(setup.placeA,setup.halfDeg,cli.strictLive,la))return;
    drawLoad("Running scenario A","building terrain, species density, and simulation",0.28f);
    CompareRunSummary sa=runHeadlessCompareScenario(la,setup.periodSec);

    glfwPollEvents();
    drawLoad("Preparing location B",setup.placeB,0.56f);
    LaunchResult lb;
    if(!prepareLaunchFromPlace(setup.placeB,setup.halfDeg,cli.strictLive,lb))return;
    drawLoad("Running scenario B","building terrain, species density, and simulation",0.78f);
    CompareRunSummary sb=runHeadlessCompareScenario(lb,setup.periodSec);
    drawLoad("Rendering comparison","bar charts + activity maps",0.98f);
    runCompareResultsGUI(win,sa,sb,setup.periodSec);
}

// ============================================================
// Main
// ============================================================
int main(int argc,char** argv){
    CliOptions cli=parseCli(argc,argv);
    if(cli.showHelp){printUsage(argv[0]);return 0;}
    gNetworkPolicy.allowNetwork.store(!cli.offline,std::memory_order_relaxed);
    gNetworkPolicy.offlineWarned.store(false,std::memory_order_relaxed);
    if(cli.offline)logI("Startup mode: offline (cache/local only).");
    else logI("Startup mode: online.");

    curl_global_init(CURL_GLOBAL_DEFAULT);
    loadExternalRealismOverrides();

    // create window first — used for GUI and sim
    if(!glfwInit()){logE("glfwInit");return 1;}
    glfwWindowHint(GLFW_CONTEXT_VERSION_MAJOR,3);
    glfwWindowHint(GLFW_CONTEXT_VERSION_MINOR,3);
    glfwWindowHint(GLFW_OPENGL_PROFILE,GLFW_OPENGL_CORE_PROFILE);
#ifdef __APPLE__
    glfwWindowHint(GLFW_OPENGL_FORWARD_COMPAT,GL_TRUE);
#endif
    glfwWindowHint(GLFW_SAMPLES,4);
    GLFWwindow* win=glfwCreateWindow(1280,820,"BiodiversityBoids",nullptr,nullptr);
    if(!win){logE("window");glfwTerminate();return 1;}
    glfwMakeContextCurrent(win);glfwSwapInterval(1);
    if(!gladLoadGLLoader((GLADloadproc)glfwGetProcAddress)){logE("glad");return 1;}
    glEnable(GL_BLEND);glBlendFunc(GL_SRC_ALPHA,GL_ONE_MINUS_SRC_ALPHA);
    glEnable(GL_PROGRAM_POINT_SIZE);

    while(!glfwWindowShouldClose(win)){
    // startup place selection and species discovery
    LaunchResult lr=runLaunchGUI(win,cli);
    if(lr.compareRequested){
        runCompareWorkflow(win,cli);
        continue;
    }
    if(!lr.launched)break;

    std::vector<SpeciesInfo>& species=lr.species;
    BBox& bbox=lr.bbox;
    LatLon center=lr.center;
    float timeScale=lr.timeScale;
    uint32_t rngSeed=cli.hasSeed?cli.seed:(uint32_t)std::random_device{}();
    logI("Simulation RNG seed: "+std::to_string(rngSeed));
    int mapRes=128;
    bool elevContoursReady=false;
    float elevContourStepM=0.0f;
    int elevContourCount=10;
    std::vector<float> elevContourVerts;
    std::optional<ElevationStats> elevStatsOverride;

    TextRenderer tr;tr.init();
    RectRenderer rr;rr.init();
    auto drawLoading=[&](const std::string& title,const std::string& detail,float progress){
        int sw=0,sh=0;glfwGetFramebufferSize(win,&sw,&sh);
        float ui=uiScaleFromViewport(sw,sh);
        tr.setScale(fc(ui*1.08f,1.0f,1.7f));
        glViewport(0,0,sw,sh);
        glClearColor(0.05f,0.09f,0.08f,1.0f);
        glClear(GL_COLOR_BUFFER_BIT);
        float panelW=std::min(860.0f*ui,std::max(340.0f,sw-80.0f*ui));
        float panelH=140.0f*ui;
        float x=(sw-panelW)*0.5f;
        float y=(sh-panelH)*0.5f;
        rr.clear();
        rr.addRect(x,y,x+panelW,y+panelH,(float)sw,(float)sh,0.08f,0.11f,0.09f,0.94f);
        rr.addRect(x,y,x+panelW,y+24.0f*ui,(float)sw,(float)sh,0.08f,0.30f,0.16f,1.0f);
        float bx=x+18.0f*ui,by=y+96.0f*ui,bw=panelW-36.0f*ui,bh=16.0f*ui;
        rr.addRect(bx,by,bx+bw,by+bh,(float)sw,(float)sh,0.15f,0.18f,0.16f,0.95f);
        rr.addRect(bx,by,bx+bw*fc(progress,0.0f,1.0f),by+bh,(float)sw,(float)sh,0.22f,0.66f,0.34f,1.0f);
        rr.draw();
        tr.clear();
        tr.addStr("LOADING",x+8.0f*ui,y+5.0f*ui,(float)sw,(float)sh,1,1,1,1.5f);
        tr.addStr(asciiClip(title,90),x+20.0f*ui,y+42.0f*ui,(float)sw,(float)sh,0.95f,0.95f,0.90f,1.6f);
        tr.addStr(asciiClip(detail,95),x+20.0f*ui,y+70.0f*ui,(float)sw,(float)sh,0.78f,0.86f,0.80f,1.35f);
        tr.addStr(std::to_string((int)std::round(fc(progress,0.0f,1.0f)*100.0f))+"%",
                  x+panelW-48.0f*ui,y+99.0f*ui,(float)sw,(float)sh,0.90f,0.95f,0.88f,1.35f);
        tr.draw();
        glfwSwapBuffers(win);
    };

    using Clock=std::chrono::steady_clock;
    auto tLoadStart=Clock::now();
    auto msBetween=[&](Clock::time_point a,Clock::time_point b){
        return (long long)std::chrono::duration_cast<std::chrono::milliseconds>(b-a).count();
    };

    glfwSetWindowTitle(win,("BiodiversityBoids — "+lr.place+" (loading environment...)").c_str());
    drawLoading("Fetching Terrain + Elevation + Weather","starting parallel requests...",0.03f);

    struct TerrainLoadResult{
        std::optional<std::string> raw;
        bool fromCache=false;
        bool stale=false;
    };
    struct ElevLoadResult{
        std::optional<ElevationGrid> grid;
        bool fromCache=false;
        bool stale=false;
    };
    struct WeatherLoadResult{
        WeatherStats weather;
        bool fromCache=false;
        bool stale=false;
    };
    std::vector<std::future<void>> refreshTasks;
    std::optional<WeatherStats> weatherOverride;

    const std::string terrainCacheDir="cache/osm";
    const std::string terrainKey=std::string(kTerrainCacheVer)+"_"+hex64(fnv64(overpassBB(bbox)));
    const std::string elevGridCacheDir="cache/elevgrid";
    const int elevGridN=20;
    const std::string elevGridKey="eg1_"+hex64(fnv64(overpassBB(bbox)+"_"+std::to_string(elevGridN)));
    const std::string weatherCacheDir="cache/weather";
    const std::string weatherKey=weatherCacheKey(center);
    const std::string weatherStableKey=weatherStableCacheKey(center);

    auto terrainFuture=std::async(std::launch::async,[&,terrainCacheDir,terrainKey]()->TerrainLoadResult{
        TerrainLoadResult out;
        out.raw=diskGet(terrainCacheDir,terrainKey);
        out.fromCache=out.raw.has_value();
        if(out.fromCache){
            if(auto age=diskAgeHours(terrainCacheDir,terrainKey))out.stale=*age>24.0*7.0;
        }else{
            logI("Fetching terrain...");
            out.raw=fetchOverpass(bbox);
            if(out.raw)diskPut(terrainCacheDir,terrainKey,*out.raw);
        }
        return out;
    });
    auto elevFuture=std::async(std::launch::async,[&,elevGridCacheDir,elevGridKey]()->ElevLoadResult{
        ElevLoadResult out;
        out.fromCache=diskGet(elevGridCacheDir,elevGridKey).has_value();
        if(out.fromCache){
            if(auto age=diskAgeHours(elevGridCacheDir,elevGridKey))out.stale=*age>24.0*30.0;
        }
        out.grid=fetchElevationGrid(bbox,20,false,25);
        return out;
    });
    auto weatherFuture=std::async(std::launch::async,[&,weatherCacheDir,weatherKey]()->WeatherLoadResult{
        WeatherLoadResult out;
        out.fromCache=diskGet(weatherCacheDir,weatherKey).has_value()
                     ||diskGet(weatherCacheDir,weatherStableKey).has_value();
        if(out.fromCache){
            if(auto age=diskAgeHours(weatherCacheDir,weatherKey))out.stale=*age>3.0;
            else if(auto ageStable=diskAgeHours(weatherCacheDir,weatherStableKey))out.stale=*ageStable>3.0;
        }
        out.weather=fetchWeatherStats(center,false,15);
        return out;
    });
    auto isReady=[&](auto& f){
        return f.wait_for(std::chrono::milliseconds(0))==std::future_status::ready;
    };
    while(!(isReady(terrainFuture)&&isReady(elevFuture)&&isReady(weatherFuture))){
        glfwPollEvents();
        bool td=isReady(terrainFuture),ed=isReady(elevFuture),wd=isReady(weatherFuture);
        int done=(td?1:0)+(ed?1:0)+(wd?1:0);
        std::string detail=std::string("terrain ")+(td?"ok":"...")+"   elevation "+(ed?"ok":"...")
                          +"   weather "+(wd?"ok":"...");
        drawLoading("Fetching Terrain + Elevation + Weather",detail,0.06f+0.30f*(done/3.0f));
        std::this_thread::sleep_for(std::chrono::milliseconds(16));
    }
    TerrainLoadResult terrainLoad=terrainFuture.get();
    ElevLoadResult elevLoad=elevFuture.get();
    WeatherLoadResult weatherLoad=weatherFuture.get();
    weatherOverride=weatherLoad.weather;
    auto tFetchDone=Clock::now();
    logI("Timing startup.fetch_parallel: "+std::to_string(msBetween(tLoadStart,tFetchDone))+" ms");

    // terrain
    GeoProj proj(bbox);
    bool terrainAvailable=false;
    std::vector<OPoly>polys;std::vector<OLine>lines;
    if(terrainLoad.raw){
        drawLoading("Building Terrain Grid","parsing OSM features...",0.42f);
        parseOverpass(*terrainLoad.raw,proj,polys,lines);
        terrainAvailable=!polys.empty()||!lines.empty();
        logI("Terrain: "+std::to_string(polys.size())+" polys, "
             +std::to_string(lines.size())+" lines");
        if(!terrainAvailable)logW("Terrain response parsed but had no usable features.");
    }else{
        logW("No terrain data.");
    }
    auto tRasterStart=Clock::now();
    Grid grid(mapRes,mapRes);
    grid.applyPolys(polys);grid.applyLines(lines);grid.bake();
    TerrainStats terrainMix=summarizeTerrain(grid);
    auto tRasterDone=Clock::now();
    logI("Timing startup.terrain_raster: "+std::to_string(msBetween(tRasterStart,tRasterDone))+" ms");
    {
        std::ostringstream os;
        os<<std::fixed<<std::setprecision(2)
          <<"Terrain mix w "<<terrainMix.water
          <<" wet "<<terrainMix.wet
          <<" f "<<terrainMix.forest
          <<" g "<<terrainMix.grass
          <<" p "<<terrainMix.park
          <<" farm "<<terrainMix.farm
          <<" urb "<<terrainMix.urban
          <<" rd "<<terrainMix.road
          <<" rv "<<terrainMix.river;
        logI(os.str());
    }
    drawLoading("Building Terrain Grid","rasterized habitat + friction map",0.52f);

    if(elevLoad.grid){
        float meanSlope=applyElevationToGrid(grid,*elevLoad.grid);
        logI("Elevation-to-terrain: mean slope index "+std::to_string(meanSlope));
        elevStatsOverride=elevationStatsFromGrid(*elevLoad.grid,bbox);
        elevContourVerts=buildElevationContourVerts(*elevLoad.grid,elevContourCount,elevContourStepM);
        elevContoursReady=!elevContourVerts.empty();
        if(elevContoursReady){
            logI("Elevation contours: "+std::to_string(elevContourCount)+" levels @ ~"
                 +std::to_string((int)std::round(elevContourStepM))+"m");
        }else{
            logW("Elevation contours unavailable: low relief or sparse elevation data.");
        }
    }else{
        logW("Elevation grid unavailable; elevation contours disabled.");
    }
    drawLoading("Applying Environmental Context","seasonality + productivity + traits",0.62f);

    // stale-while-revalidate background refresh (cache is used immediately).
    if(terrainLoad.fromCache&&terrainLoad.stale){
        logI("Terrain cache stale; refreshing in background.");
        refreshTasks.push_back(std::async(std::launch::async,[bbox,terrainCacheDir,terrainKey](){
            auto raw=fetchOverpass(bbox,12,true);
            if(raw)diskPut(terrainCacheDir,terrainKey,*raw);
        }));
    }
    if(elevLoad.fromCache&&elevLoad.stale){
        logI("Elevation grid cache stale; refreshing in background.");
        refreshTasks.push_back(std::async(std::launch::async,[bbox](){
            (void)fetchElevationGrid(bbox,20,true,8);
        }));
    }
    if(weatherLoad.fromCache&&weatherLoad.stale){
        logI("Weather cache stale; refreshing in background.");
        refreshTasks.push_back(std::async(std::launch::async,[center](){
            (void)fetchWeatherStats(center,true,6);
        }));
    }

    auto tEnvStart=Clock::now();
    EnvContext env=buildEnvContext(bbox,center,grid,elevStatsOverride,weatherOverride);
    applyEnvToSpecies(species,env);
    auto tEnvDone=Clock::now();
    logI("Timing startup.env_context: "+std::to_string(msBetween(tEnvStart,tEnvDone))+" ms");
    {
        std::ostringstream os;
        os<<std::fixed<<std::setprecision(2)
          <<"Env season "<<env.season
          <<" prod "<<env.productivity
          <<" river "<<env.riverFrac
          <<" weather(T "<<env.weather.tempC<<"C, P "<<env.weather.precipMm
          <<"mm, W "<<env.weather.windMs<<"m/s)";
        if(env.elev.ok)os<<" elev "<<std::setprecision(0)<<env.elev.meanM
                        <<"m relief "<<env.elev.reliefM<<"m";
        logI(os.str());
    }
    {
        const RealismBenchmarkProfile& rb=realismProfileForTerrain(terrainMix);
        std::ostringstream os;
        os<<std::fixed<<std::setprecision(2)
          <<"Realism benchmark profile "<<rb.name
          <<" detect["<<rb.detectGoodLo<<","<<rb.detectGoodHi<<"]"
          <<" kill["<<rb.killGoodLo<<","<<rb.killGoodHi<<"]"
          <<" kpd "<<rb.predatorKpdRef;
        logI(os.str());
    }
    const RealismBenchmarkProfile& runBenchmark=realismProfileForTerrain(terrainMix);

    const float halfDegActual=(float)((bbox.n-bbox.s)*0.5);
    TelemetryCsvExporter exporter;
    if(!cli.exportCsvPath.empty()){
        bool ok=exporter.openFile(cli.exportCsvPath,lr.place,halfDegActual,rngSeed,
                                  cli.exportIntervalSec,terrainMix,env,runBenchmark);
        if(ok)logI("CSV export enabled: "+cli.exportCsvPath
                   +" (interval "+std::to_string(cli.exportIntervalSec)+" sim sec"
                   +(cli.exportAgents?"; agent rows on":"; agent rows off")+")");
        else logE("Failed to open CSV export path: "+cli.exportCsvPath);
    }

    drawLoading("Fetching Species Occurrences","progressive spawn enabled",0.70f);

    glfwSetWindowTitle(win,("BiodiversityBoids — "+lr.place+" (fetching occurrences...)").c_str());

    struct SpawnPlan{
        int cnt=0;
        int representedTarget=0;
        bool isPred=false;
    };
    std::vector<SpawnPlan> spawnPlans(species.size());
    int totalSightings=0;
    for(auto& sp:species)totalSightings+=std::max(1,sp.sightings);
    int visualBudget=260;
    float prodBoost=fl(0.85f,1.35f,fc((env.productivity-0.55f)/1.10f,0.0f,1.0f));
    int maxAgentCapacity=0;
    for(int si=0;si<(int)species.size();si++){
        bool isPred=species[si].role==Role::Predator;
        float frac=(float)species[si].sightings/std::max(1,totalSightings);
        int cnt=isPred?std::max(2,(int)(frac*(visualBudget*0.18f)))
                      :std::max(8,(int)(frac*visualBudget));
        cnt=std::min(cnt,isPred?12:64);
        int representedTarget=cnt;
        if(!isPred){
           float mult=species[si].role==Role::Herbivore?5.5f:4.2f;
           representedTarget=(int)std::round(species[si].sightings*mult*prodBoost);
           representedTarget=std::max(representedTarget,cnt*2);
           representedTarget=std::min(representedTarget,12000);
        }
        cnt=std::max(1,std::min(cnt,representedTarget));
        spawnPlans[(size_t)si]={cnt,representedTarget,isPred};
        maxAgentCapacity+=cnt;
    }
    for(int si=0;si<(int)species.size();si++){
        auto& sp=species[(size_t)si];
        const auto& plan=spawnPlans[(size_t)si];
        float capMul=sp.role==Role::Predator?1.45f:sp.role==Role::Herbivore?1.30f:1.22f;
        sp.carryingCap=std::max(plan.cnt*2,(int)std::round(plan.representedTarget*capMul));
    }

    // Build densities in background while the render loop runs.
    std::vector<Density> densities;
    densities.reserve(species.size());
    for(size_t i=0;i<species.size();i++)densities.emplace_back(mapRes,mapRes);
    std::vector<std::atomic<uint8_t>> densityState(species.size());
    for(auto& st:densityState)st.store(0,std::memory_order_relaxed);
    std::atomic<int> densityDone{0};
    std::atomic<int> nextDensityIdx{0};
    std::atomic<bool> cancelDensityWorkers{false};
    int hw=(int)std::thread::hardware_concurrency();
    int workers=std::max(1,std::min({4,hw>0?hw:4,(int)species.size()}));
    std::vector<std::thread> densityWorkers;
    densityWorkers.reserve((size_t)workers);
    for(int w=0;w<workers;w++){
        densityWorkers.emplace_back([&](){
            for(;;){
                if(cancelDensityWorkers.load(std::memory_order_relaxed))break;
                int si=nextDensityIdx.fetch_add(1,std::memory_order_relaxed);
                if(si>=(int)species.size())break;
                const SpeciesInfo& sp=species[(size_t)si];
                logI("Building density for: "+sp.scientificName);
                Density df=buildDensityFromGBIF(bbox,proj,sp.scientificName,mapRes,300);
                double sum=0;for(float v:df.raw())sum+=v;
                if(sum<1e-6){
                    logI("Habitat fallback for "+sp.scientificName);
                    df=buildHabitatFallback(grid,mapRes,sp);
                }
                densities[(size_t)si]=std::move(df);
                densityState[(size_t)si].store(1,std::memory_order_release);
                densityDone.fetch_add(1,std::memory_order_relaxed);
            }
        });
    }

    // spawn agents progressively as species densities become available.
    std::mt19937 rng{rngSeed};
    std::vector<Agent>agents;
    agents.reserve((size_t)std::max(1,maxAgentCapacity));
    uint32_t nextAgentId=1;
    std::vector<uint8_t>spawnedSpecies(species.size(),0);
    Density predatorSpawn(mapRes,mapRes);
    bool predatorSpawnReady=false;
    long long representedTotal=0;
    bool totalLogged=false;
    std::uniform_real_distribution<float>uni01(0,1);
    auto spawnSpecies=[&](int si,const Density& spawnDf){
        if(si<0||si>=(int)species.size())return;
        const auto& plan=spawnPlans[(size_t)si];
        bool isPred=plan.isPred;
        int cnt=std::max(1,plan.cnt);
        int representedTarget=std::max(cnt,plan.representedTarget);
        int unitsBase=std::max(1,representedTarget/cnt);
        int rem=std::max(0,representedTarget-unitsBase*cnt);
        logI(species[(size_t)si].commonName+" -> "+std::to_string(cnt)
             +" agents representing "+std::to_string(representedTarget));
        std::uniform_real_distribution<float>ang(0,2*kPi);
        for(int i=0;i<cnt;i++){
            Vec2 p=isPred&&uni01(rng)<0.85f?sampleDensity(spawnDf,rng):sampleDensity(densities[(size_t)si],rng);
            for(int t=0;t<10;t++){
                if((grid.sample(p).mask&tkB(TK::Water))==0
                   ||species[(size_t)si].prefWater>0.6f
                   ||species[(size_t)si].waterCross>0.65f)break;
                p=isPred?sampleDensity(spawnDf,rng):sampleDensity(densities[(size_t)si],rng);
            }
            float a=ang(rng);
            Cell spawnCell=grid.sample(p);
            Agent ag;ag.spIdx=si;ag.pos=p;ag.home=p;ag.wandAng=a;ag.alive=true;
            ag.id=nextAgentId++;
            ag.units=isPred?1:(unitsBase+(i<rem?1:0));
            ag.vel=Vec2(cosf(a)*species[(size_t)si].maxSpd*0.2f,sinf(a)*species[(size_t)si].maxSpd*0.2f);
            ag.terrR=isPred?0.46f:0.20f;
            ag.hunger=isPred?0.5f:0.15f;ag.stamina=1;
            ag.energy=isPred?0.86f:0.92f;
            ag.killCd=0.0f;
            ag.attackCd=isPred?species[(size_t)si].attackIntervalSec*fl(0.10f,0.50f,uni01(rng)):0.0f;
            ag.chaseFatigue=isPred?fl(0.03f,0.16f,uni01(rng)):0.0f;
            ag.killBudget=isPred?species[(size_t)si].killBudgetPerDay*fl(0.35f,0.85f,uni01(rng)):0.0f;
            ag.feedCd=species[(size_t)si].feedIntervalSec*uni01(rng);
            ag.ageNorm=isPred?fl(0.22f,0.76f,uni01(rng)):fl(0.12f,0.72f,uni01(rng));
            ag.reproCd=fl(1800.0f,10800.0f,uni01(rng));
            ag.memFoodPos=p;ag.memSafePos=p;ag.memPreyPos=p;
            ag.memFoodQ=fc(spawnCell.food,0.0f,1.0f)*0.35f;
            ag.memSafeQ=fc(spawnCell.cover*(1.0f-spawnCell.risk),0.0f,1.0f)*0.35f;
            ag.memPreyQ=0.0f;
            ag.stateDecideCd=fl(1.0f,6.0f,uni01(rng));
            ag.stateSpdMul=fc((isPred?1.05f:0.95f)+(uni01(rng)-0.5f)*0.24f,0.55f,1.45f);
            ag.stateTurnMul=fc((species[(size_t)si].body==BodyType::Aerial?0.78f:1.0f)+(uni01(rng)-0.5f)*0.26f,0.50f,1.55f);
            ag.lodPhase=(uint8_t)(rng()&3);
            representedTotal+=std::max(1,ag.units);
            agents.push_back(ag);
        }
    };
    auto trySpawnLoadedSpecies=[&](){
        for(int si=0;si<(int)species.size();si++){
            if(spawnedSpecies[(size_t)si])continue;
            if(species[(size_t)si].role==Role::Predator)continue;
            if(!densityState[(size_t)si].load(std::memory_order_acquire))continue;
            spawnSpecies(si,densities[(size_t)si]);
            spawnedSpecies[(size_t)si]=1;
        }
        if(!predatorSpawnReady){
            bool preyReady=true;
            for(int si=0;si<(int)species.size();si++){
                if(species[(size_t)si].role==Role::Predator)continue;
                if(!densityState[(size_t)si].load(std::memory_order_acquire)){preyReady=false;break;}
            }
            if(preyReady){
                predatorSpawn=buildPredatorSpawnDensity(densities,species,mapRes);
                predatorSpawnReady=true;
            }
        }
        if(predatorSpawnReady){
            for(int si=0;si<(int)species.size();si++){
                if(spawnedSpecies[(size_t)si])continue;
                if(species[(size_t)si].role!=Role::Predator)continue;
                if(!densityState[(size_t)si].load(std::memory_order_acquire))continue;
                spawnSpecies(si,predatorSpawn);
                spawnedSpecies[(size_t)si]=1;
            }
        }
        if(!totalLogged){
            bool allSpawned=true;
            for(uint8_t f:spawnedSpecies)if(!f){allSpawned=false;break;}
            if(allSpawned){
                logI("Total agents: "+std::to_string(agents.size())
                     +" representing "+std::to_string(representedTotal));
                totalLogged=true;
            }
        }
    };
    trySpawnLoadedSpecies();

    glfwSetWindowTitle(win,("BiodiversityBoids — "+lr.place+" (building densities...)").c_str());
    while(densityDone.load(std::memory_order_relaxed)<(int)species.size()){
        glfwPollEvents();
        trySpawnLoadedSpecies();
        int done=densityDone.load(std::memory_order_relaxed);
        int spawned=0;for(uint8_t f:spawnedSpecies)if(f)spawned++;
        std::ostringstream detail;
        detail<<"densities "<<done<<"/"<<species.size()
              <<"   spawned "<<spawned<<"/"<<species.size()
              <<"   agents "<<agents.size();
        float p=0.72f+0.22f*(species.empty()?1.0f:(float)done/(float)species.size());
        drawLoading("Building Species Occurrence Densities",detail.str(),p);
        std::this_thread::sleep_for(std::chrono::milliseconds(16));
    }
    trySpawnLoadedSpecies();
    drawLoading("Preparing Simulation","finalizing renderer...",0.96f);

    SHash sh(48);

    // shaders
    const char* bgVS=R"(#version 330 core
layout(location=0)in vec2 aPos;layout(location=1)in vec3 aCol;
out vec3 vCol;
void main(){vCol=aCol;gl_Position=vec4(aPos*2.0-1.0,0,1);})";
    const char* bgFS=R"(#version 330 core
in vec3 vCol;out vec4 FragColor;
void main(){FragColor=vec4(vCol,1.0);})";
    const char* elevVS=R"(#version 330 core
layout(location=0)in vec2 aPos;layout(location=1)in vec4 aCol;
out vec4 vCol;
void main(){vCol=aCol;gl_Position=vec4(aPos*2.0-1.0,0,1);})";
    const char* elevFS=R"(#version 330 core
in vec4 vCol;out vec4 FragColor;
void main(){FragColor=vCol;})";
    const char* agVS=R"(#version 330 core
layout(location=0)in vec2 aPos;
layout(location=1)in vec4 aCol;
layout(location=2)in float aSz;
layout(location=3)in float aAng;
layout(location=4)in float aState;
out vec4 vCol;
out float vAng;
out float vState;
void main(){vec2 ndc=aPos*2.0-1.0;ndc.y=-ndc.y;
            gl_Position=vec4(ndc,0,1);gl_PointSize=aSz;
            vCol=aCol;vAng=aAng;vState=aState;})";
    const char* agFS=R"(#version 330 core
in vec4 vCol;
in float vAng;
in float vState;
out vec4 FragColor;
void main(){
    vec2 p=gl_PointCoord*2.0-1.0;
    float ca=cos(vAng),sa=sin(vAng);
    vec2 pr=vec2(ca*p.x+sa*p.y,-sa*p.x+ca*p.y); // forward +x in rotated frame
    float r=dot(pr,pr);
    float body=1.0-smoothstep(0.78,1.02,r);
    float core=1.0-smoothstep(0.0,0.26,r);
    float head=smoothstep(0.15,0.95,pr.x)*(1.0-smoothstep(0.08,0.55,abs(pr.y)));
    float tail=smoothstep(0.30,1.0,-pr.x)*(1.0-smoothstep(0.05,0.42,abs(pr.y)));
    float glyph=max(body,mix(0.45*tail+0.75*head,0.75*head+0.25*tail,clamp(vState,0.0,1.0)));
    if(glyph<0.05)discard;
    vec3 col=mix(vCol.rgb*0.75,vec3(1.0,0.96,0.82),core*0.7);
    col=mix(col,vCol.rgb,body);
    col+=vec3(0.16,0.10,0.06)*head*0.35;
    float alpha=vCol.a*(0.18+0.72*glyph+0.25*core);
    FragColor=vec4(col,alpha);})";
    GLuint bgProg=mkProg(bgVS,bgFS),elevProg=mkProg(elevVS,elevFS),agProg=mkProg(agVS,agFS);

    // terrain mesh
    std::vector<float>bgVerts;
    bgVerts.reserve((size_t)(grid.w_*grid.h_*6*5));
    auto slopeAt=[&](int xx,int yy){
        xx=std::max(0,std::min(grid.w_-1,xx));
        yy=std::max(0,std::min(grid.h_-1,yy));
        return grid.at(xx,yy).slope;
    };
    auto cellCol=[&](const Cell& c,int x,int y)->std::array<float,3>{
        std::array<float,3>col{0.24f,0.33f,0.21f};
        if((c.mask&tkB(TK::Water)) !=0)col={0.18f,0.42f,0.72f};
        else{
            bool hasLand=(c.mask&tkB(TK::Forest))||(c.mask&tkB(TK::Park))||(c.mask&tkB(TK::Grass))||
                         (c.mask&tkB(TK::Wet))||(c.mask&tkB(TK::Farm))||(c.mask&tkB(TK::Urban));
            if((c.mask&tkB(TK::River)) !=0&&!hasLand)col={0.18f,0.55f,0.68f};
            else if((c.mask&tkB(TK::Forest))!=0)col={0.08f,0.38f,0.12f};
            else if((c.mask&tkB(TK::Park))  !=0)col={0.18f,0.52f,0.20f};
            else if((c.mask&tkB(TK::Grass)) !=0)col={0.38f,0.65f,0.22f};
            else if((c.mask&tkB(TK::Wet))   !=0)col={0.28f,0.52f,0.38f};
            else if((c.mask&tkB(TK::Farm))  !=0)col={0.68f,0.72f,0.28f};
            else if((c.mask&tkB(TK::Urban)) !=0)col={0.42f,0.40f,0.40f};
            else if((c.mask&tkB(TK::Road))  !=0)col={0.55f,0.50f,0.42f};
        }

        // Subtle relief lighting + micro-variation prevents flat, posterized terrain.
        float sx=slopeAt(x+1,y)-slopeAt(x-1,y);
        float sy=slopeAt(x,y+1)-slopeAt(x,y-1);
        float reliefLight=fc(1.0f+(-0.18f*sx+0.14f*sy),0.88f,1.14f);
        float micro=1.0f+(hash01i(x,y)-0.5f)*0.06f;
        float shade=reliefLight*micro;
        col[0]*=shade;col[1]*=shade;col[2]*=shade;

        float slopeShade=fl(1.0f,0.72f,c.slope);
        col[0]*=slopeShade;col[1]*=slopeShade;col[2]*=slopeShade;
        float humanTint=fc(c.human*0.35f,0.0f,0.35f);
        col[0]=fl(col[0],0.46f,humanTint);
        col[1]=fl(col[1],0.37f,humanTint);
        col[2]=fl(col[2],0.31f,humanTint);
        col[0]=fc(col[0],0.0f,1.0f);
        col[1]=fc(col[1],0.0f,1.0f);
        col[2]=fc(col[2],0.0f,1.0f);
        return col;};
    for(int y=0;y<grid.h_;y++)for(int x=0;x<grid.w_;x++){
        auto col=cellCol(grid.at(x,y),x,y);
        float x0=(float)x/grid.w_,y0=(float)y/grid.h_;
        float x1=(float)(x+1)/grid.w_,y1=(float)(y+1)/grid.h_;
        float sy0=1-y1,sy1=1-y0;
        float q[6][5]={{x0,sy0,col[0],col[1],col[2]},{x1,sy0,col[0],col[1],col[2]},
                       {x1,sy1,col[0],col[1],col[2]},{x0,sy0,col[0],col[1],col[2]},
                       {x1,sy1,col[0],col[1],col[2]},{x0,sy1,col[0],col[1],col[2]}};
        for(auto& v:q)for(float f:v)bgVerts.push_back(f);}
    GLuint bgVAO,bgVBO;
    glGenVertexArrays(1,&bgVAO);glGenBuffers(1,&bgVBO);
    glBindVertexArray(bgVAO);glBindBuffer(GL_ARRAY_BUFFER,bgVBO);
    glBufferData(GL_ARRAY_BUFFER,(GLsizeiptr)(bgVerts.size()*4),bgVerts.data(),GL_STATIC_DRAW);
    glVertexAttribPointer(0,2,GL_FLOAT,GL_FALSE,20,(void*)0);glEnableVertexAttribArray(0);
    glVertexAttribPointer(1,3,GL_FLOAT,GL_FALSE,20,(void*)8);glEnableVertexAttribArray(1);
    glBindVertexArray(0);

    GLuint elevContourVAO=0,elevContourVBO=0;
    if(elevContoursReady){
        glGenVertexArrays(1,&elevContourVAO);glGenBuffers(1,&elevContourVBO);
        glBindVertexArray(elevContourVAO);glBindBuffer(GL_ARRAY_BUFFER,elevContourVBO);
        glBufferData(GL_ARRAY_BUFFER,(GLsizeiptr)(elevContourVerts.size()*4),elevContourVerts.data(),GL_STATIC_DRAW);
        glVertexAttribPointer(0,2,GL_FLOAT,GL_FALSE,24,(void*)0);glEnableVertexAttribArray(0);
        glVertexAttribPointer(1,4,GL_FLOAT,GL_FALSE,24,(void*)8);glEnableVertexAttribArray(1);
        glBindVertexArray(0);
    }

    // agent VBO
    struct AV{float x,y,r,g,b,a,sz,ang,st;};
    size_t agentCapacity=(size_t)std::max(1,maxAgentCapacity*3);
    std::vector<AV>av;av.reserve(agentCapacity);
    GLuint agVAO,agVBO;
    glGenVertexArrays(1,&agVAO);glGenBuffers(1,&agVBO);
    glBindVertexArray(agVAO);glBindBuffer(GL_ARRAY_BUFFER,agVBO);
    glBufferData(GL_ARRAY_BUFFER,(GLsizeiptr)(agentCapacity*sizeof(AV)),nullptr,GL_STREAM_DRAW);
    glVertexAttribPointer(0,2,GL_FLOAT,GL_FALSE,sizeof(AV),(void*)0); glEnableVertexAttribArray(0);
    glVertexAttribPointer(1,4,GL_FLOAT,GL_FALSE,sizeof(AV),(void*)8); glEnableVertexAttribArray(1);
    glVertexAttribPointer(2,1,GL_FLOAT,GL_FALSE,sizeof(AV),(void*)24);glEnableVertexAttribArray(2);
    glVertexAttribPointer(3,1,GL_FLOAT,GL_FALSE,sizeof(AV),(void*)28);glEnableVertexAttribArray(3);
    glVertexAttribPointer(4,1,GL_FLOAT,GL_FALSE,sizeof(AV),(void*)32);glEnableVertexAttribArray(4);
    glBindVertexArray(0);

    // per-species live counts (dots + represented population)
    std::vector<int>liveCounts(species.size(),0);
    std::vector<int>liveRepresented(species.size(),0);
    SimMetrics metricsTotal{};
    SimMetrics metricsHudPrev{};
    std::string metricsHud="det --% kill --% turn -- speed -- conf --%";
    double hudDetRate=0.0,hudKillRate=0.0;
    std::vector<double>spHungerSum(species.size(),0.0);
    std::vector<double>spEnergySum(species.size(),0.0);
    std::vector<double>spStaminaSum(species.size(),0.0);
    std::vector<double>spSpeedNormSum(species.size(),0.0);
    std::vector<double>spAgeNormSum(species.size(),0.0);
    std::vector<double>spKillBudgetSum(species.size(),0.0);
    std::vector<double>spChaseFatigueSum(species.size(),0.0);
    std::vector<std::array<int,5>>spStateCounts(species.size());
    for(auto& st:spStateCounts)st={0,0,0,0,0};
    uint64_t exportSampleIdx=0;
    float nextExportSimSec=0.0f;
    bool exportInitialPending=exporter.enabled;
    const float exportBtnWBase=124.0f;
    const float exportBtnHBase=18.0f;
    const float returnBtnWBase=124.0f;
    const float returnBtnHBase=18.0f;
    int demoBirthsTotal=0,demoDeathsTotal=0,demoExpiredTotal=0;
    float realismScore=0.55f;
    std::string realismCell="REALISM --";
    float realismDetect=0.0f,realismKill=0.0f,realismPredRate=0.0f;
    float realismCond=0.0f,realismHabitat=0.0f,realismPop=0.0f,realismConf=0.0f;
    double baselinePopRef=-1.0;
    std::vector<float>popHistory;
    std::vector<float>predPopHistory;
    const size_t popHistoryMax=180;

    glfwSetWindowTitle(win,("BiodiversityBoids — "+lr.place).c_str());

    bool paused=false,prevSp=false,prevUp=false,prevDn=false;
    bool returnToLauncher=false;
    bool prevReturn=false;
    bool prevEsc=false,prevX=false,prevC=false,prevP=false,prevMouseL=false;
    bool exportMenuOpen=false;
    std::string exportUiStatus;
    auto last=std::chrono::high_resolution_clock::now();
    double accT=0;int frames=0;
    float effectiveScale=0.0f;
    bool simStepCapped=false;
    float simClockSec=0.0f;
    uint64_t simTick=0;
    std::vector<int>predKillsWindow(species.size(),0);
    std::vector<float>homeDistWindow(species.size(),0.0f);
    std::vector<float>homeSamplesWindow(species.size(),0.0f);

    while(!glfwWindowShouldClose(win)){
        glfwPollEvents();
        int fbw=0,fbh=0;
        glfwGetFramebufferSize(win,&fbw,&fbh);
        if(fbw<1)fbw=1;
        if(fbh<1)fbh=1;
        float sw=(float)fbw,sh2=(float)fbh;
        float uiHud=uiScaleFromViewport((int)sw,(int)sh2);
        float textMul=fc(uiHud*1.04f,1.0f,1.55f);
        tr.setScale(textMul);
        float topBarH=24.0f*uiHud;
        float exportBtnW=exportBtnWBase*uiHud;
        float exportBtnH=exportBtnHBase*uiHud;
        float returnBtnW=returnBtnWBase*uiHud;
        float returnBtnH=returnBtnHBase*uiHud;
        float exportBtnX=sw-exportBtnW-10.0f*uiHud;
        float exportBtnY=3.0f*uiHud;
        float returnBtnX=exportBtnX-returnBtnW-8.0f*uiHud;
        float returnBtnY=3.0f*uiHud;
        float realismCellY=exportBtnY+exportBtnH+4.0f*uiHud;
        float realismCellH=16.0f*uiHud;
        float realismBreakW=168.0f*uiHud,realismBreakH=78.0f*uiHud;
        float realismBreakX=std::max(6.0f*uiHud,exportBtnX-174.0f*uiHud);
        float realismBreakY=exportBtnY+2.0f*uiHud;
        float controlBottom=std::max(realismCellY+realismCellH,realismBreakY+realismBreakH);
        float exportMenuW=176.0f*uiHud;
        float exportMenuRowH=22.0f*uiHud;
        float exportMenuPad=4.0f*uiHud;
        float exportMenuH=exportMenuPad*2.0f+exportMenuRowH*2.0f;
        float exportMenuX=fc(exportBtnX+exportBtnW-exportMenuW,6.0f*uiHud,sw-exportMenuW-6.0f*uiHud);
        float exportMenuY=exportBtnY+exportBtnH+6.0f*uiHud;
        if(exportMenuY<controlBottom+4.0f*uiHud)exportMenuY=controlBottom+6.0f*uiHud;
        if(exportMenuY+exportMenuH>sh2-6.0f*uiHud){
            exportMenuY=std::max(topBarH+2.0f*uiHud,exportBtnY-exportMenuH-6.0f*uiHud);
        }
        double mx=0.0,my=0.0;
        glfwGetCursorPos(win,&mx,&my);
        bool mouseCur=glfwGetMouseButton(win,GLFW_MOUSE_BUTTON_LEFT)==GLFW_PRESS;
        bool mouseClick=mouseCur&&!prevMouseL;
        prevMouseL=mouseCur;
        auto inRect=[&](double x,double y,float rx,float ry,float rw,float rh){
            return x>=rx&&x<=rx+rw&&y>=ry&&y<=ry+rh;
        };
        bool exportBtnHot=inRect(mx,my,exportBtnX,exportBtnY,exportBtnW,exportBtnH);
        bool returnBtnHot=inRect(mx,my,returnBtnX,returnBtnY,returnBtnW,returnBtnH);
        bool exportMenuHot=inRect(mx,my,exportMenuX,exportMenuY,exportMenuW,exportMenuH);
        bool csvOptHot=inRect(mx,my,exportMenuX+exportMenuPad,exportMenuY+exportMenuPad,
                              exportMenuW-exportMenuPad*2.0f,exportMenuRowH);
        bool pdfOptHot=inRect(mx,my,exportMenuX+exportMenuPad,exportMenuY+exportMenuPad+exportMenuRowH,
                              exportMenuW-exportMenuPad*2.0f,exportMenuRowH);

        bool escNow=glfwGetKey(win,GLFW_KEY_ESCAPE)==GLFW_PRESS;
        if(escNow&&!prevEsc){
            if(exportMenuOpen)exportMenuOpen=false;
            else glfwSetWindowShouldClose(win,1);
        }
        prevEsc=escNow;
        bool rk=glfwGetKey(win,GLFW_KEY_F9)==GLFW_PRESS;
        bool returnHit=(rk&&!prevReturn)||(mouseClick&&returnBtnHot);
        prevReturn=rk;
        if(returnHit){returnToLauncher=true;break;}
        bool sp=glfwGetKey(win,GLFW_KEY_SPACE)==GLFW_PRESS;
        if(sp&&!prevSp)paused=!paused;prevSp=sp;
        bool up=glfwGetKey(win,GLFW_KEY_UP)==GLFW_PRESS;
        bool dn=glfwGetKey(win,GLFW_KEY_DOWN)==GLFW_PRESS;
        bool xk=glfwGetKey(win,GLFW_KEY_X)==GLFW_PRESS;
        bool exportToggle=(xk&&!prevX)||(mouseClick&&exportBtnHot);
        prevX=xk;
        if(exportToggle)exportMenuOpen=!exportMenuOpen;
        bool ck=glfwGetKey(win,GLFW_KEY_C)==GLFW_PRESS;
        bool pk=glfwGetKey(win,GLFW_KEY_P)==GLFW_PRESS;
        bool csvPick=exportMenuOpen&&((ck&&!prevC)||(mouseClick&&csvOptHot));
        bool pdfPick=exportMenuOpen&&((pk&&!prevP)||(mouseClick&&pdfOptHot));
        prevC=ck;prevP=pk;
        if(exportMenuOpen&&mouseClick&&!exportBtnHot&&!exportMenuHot)exportMenuOpen=false;

        if(csvPick){
            exportMenuOpen=false;
            if(exporter.enabled){
                exporter.enabled=false;
                if(exporter.out.is_open())exporter.out.close();
                logI("CSV export disabled.");
                exportUiStatus="CSV export disabled.";
            }else{
                std::string path=cli.exportCsvPath;
                if(path.empty()){
                    auto picked=promptCsvSavePath();
                    if(picked)path=*picked;
                }
                if(path.empty()){
                    path=defaultExportPath("boids_export","csv");
                }
                bool ok=exporter.openFile(path,lr.place,halfDegActual,rngSeed,
                                          cli.exportIntervalSec,terrainMix,env,runBenchmark);
                if(ok){
                    exportSampleIdx=0;
                    exportInitialPending=true;
                    nextExportSimSec=simClockSec;
                    logI("CSV export enabled: "+path);
                    exportUiStatus="CSV export enabled.";
                }else{
                    logE("Failed to open CSV export path: "+path);
                    exportUiStatus="CSV export failed.";
                }
            }
        }
        if(pdfPick){
            exportMenuOpen=false;
            auto picked=promptPdfSavePath();
            std::string path=picked?*picked:std::string();
            if(path.empty()){
                path=defaultExportPath("boids_report","pdf");
            }
            std::time_t nowWall=std::time(nullptr);
            std::tm tmNow{};
#ifdef _WIN32
            localtime_s(&tmNow,&nowWall);
#else
            if(std::tm* t=std::localtime(&nowWall))tmNow=*t;
#endif
            char tbuf[64]{};
            std::strftime(tbuf,sizeof(tbuf),"%Y-%m-%d %H:%M:%S",&tmNow);
            std::vector<int> repBySpecies(species.size(),0);
            int liveAgentsNow=0,livePopNow=0,predAgentsNow=0,predPopNow=0;
            for(const auto& ag:agents){
                if(!ag.alive)continue;
                int si=ag.spIdx;
                int units=std::max(1,ag.units);
                liveAgentsNow++;
                livePopNow+=units;
                if(si>=0&&si<(int)species.size()){
                    repBySpecies[(size_t)si]+=units;
                    if(species[(size_t)si].role==Role::Predator){
                        predAgentsNow++;
                        predPopNow+=units;
                    }
                }
            }
            double detRateAll=metricsTotal.detectAttempts>1e-6
                              ?metricsTotal.detectHits/metricsTotal.detectAttempts:0.0;
            double killRateAll=metricsTotal.predAttempts>1e-6
                               ?metricsTotal.predKills/metricsTotal.predAttempts:0.0;
            std::vector<std::pair<int,int>> rank;
            rank.reserve(species.size());
            for(int si=0;si<(int)species.size();si++){
                rank.push_back({repBySpecies[(size_t)si],si});
            }
            std::sort(rank.begin(),rank.end(),[](const auto& a,const auto& b){
                if(a.first!=b.first)return a.first>b.first;
                return a.second<b.second;
            });
            SimPdfReportData report;
            report.place=lr.place;
            report.generatedAt=tbuf;
            report.simClockSec=simClockSec;
            report.timeScaleSet=timeScale;
            report.timeScaleEff=effectiveScale;
            report.liveAgents=liveAgentsNow;
            report.livePopulation=livePopNow;
            report.predAgents=predAgentsNow;
            report.predPopulation=predPopNow;
            report.detectRate=detRateAll;
            report.killRate=killRateAll;
            report.births=demoBirthsTotal;
            report.deaths=demoDeathsTotal;
            report.expired=demoExpiredTotal;
            report.realismScore=realismScore;
            report.realismDetect=realismDetect;
            report.realismKill=realismKill;
            report.realismPredRate=realismPredRate;
            report.realismCond=realismCond;
            report.realismHabitat=realismHabitat;
            report.realismPop=realismPop;
            report.realismConf=realismConf;
            report.terrain=terrainMix;
            report.env=env;
            report.popHistory=popHistory;
            report.predPopHistory=predPopHistory;
            report.activityHeat=buildAgentHeatSnapshot(agents,64);
            report.activityHeatN=64;
            for(const auto& pr:rank){
                if((int)report.topSpecies.size()>=10)break;
                if(pr.first<=0)continue;
                int si=pr.second;
                const auto& sp2=species[(size_t)si];
                std::string name=sp2.commonName.empty()?sp2.scientificName:sp2.commonName;
                report.topSpecies.push_back({name,pr.first});
            }
            bool ok=exportSimulationPdfV2(path,report);
            if(ok){
                logI("PDF report exported: "+path);
                exportUiStatus="PDF report exported.";
            }else{
                logE("PDF report export failed: "+path);
                exportUiStatus="PDF report export failed.";
            }
        }
        if(up&&!prevUp)timeScale=std::min(timeScale*1.5f,500.f);
        if(dn&&!prevDn)timeScale=std::max(timeScale/1.5f,1.f);
        prevUp=up;prevDn=dn;
        trySpawnLoadedSpecies();

        auto now=std::chrono::high_resolution_clock::now();
        float rawDt=std::chrono::duration<float>(now-last).count();last=now;
        rawDt=std::min(rawDt,0.05f);
        simStepCapped=false;
        if(!paused){
            float simDt=0.016f;
            float requested=timeScale*rawDt/simDt;
            float clamped=std::max(1.f,std::min(requested,60.f));
            int steps=(int)clamped;
            effectiveScale=rawDt>1e-7f?(steps*simDt/rawDt):0.0f;
            simStepCapped=requested>60.0f;
            for(int s=0;s<steps;s++){
                float dayFrac=fmodf(simClockSec/86400.0f,1.0f);
                updateSim(agents,species,grid,sh,simDt,dayFrac,rng,simTick,
                          predKillsWindow,homeDistWindow,homeSamplesWindow,metricsTotal);
                DemographyDelta dd=applyPopulationDynamics(agents,species,rng,simDt);
                demoBirthsTotal+=dd.births;
                demoDeathsTotal+=dd.deaths;
                demoExpiredTotal+=dd.expiredAgents;
                simClockSec+=simDt;
                simTick++;
            }
        }else effectiveScale=0.0f;

        // pack draw data
        av.clear();
        std::fill(liveCounts.begin(),liveCounts.end(),0);
        std::fill(liveRepresented.begin(),liveRepresented.end(),0);
        std::fill(spHungerSum.begin(),spHungerSum.end(),0.0);
        std::fill(spEnergySum.begin(),spEnergySum.end(),0.0);
        std::fill(spStaminaSum.begin(),spStaminaSum.end(),0.0);
        std::fill(spSpeedNormSum.begin(),spSpeedNormSum.end(),0.0);
        std::fill(spAgeNormSum.begin(),spAgeNormSum.end(),0.0);
        std::fill(spKillBudgetSum.begin(),spKillBudgetSum.end(),0.0);
        std::fill(spChaseFatigueSum.begin(),spChaseFatigueSum.end(),0.0);
        for(auto& st:spStateCounts)st={0,0,0,0,0};
        std::array<int,5>globalStateCounts{0,0,0,0,0};
        double globalHungerSum=0.0,globalEnergySum=0.0,globalStaminaSum=0.0;
        double globalAgeNormSum=0.0;
        double globalKillBudgetSum=0.0,globalChaseFatigueSum=0.0;
        int groundAgents=0,groundOnWater=0;
        int totalLiveAgents=0,totalLivePop=0;
        float ps=(float)std::max(4,std::min(16,(int)round(sqrt((double)fbw*fbh)/185.0)));
        for(auto& a:agents){
            if(!a.alive)continue;
            int si=a.spIdx;
            liveCounts[si]++;
            liveRepresented[si]+=std::max(1,a.units);
            totalLiveAgents++;
            totalLivePop+=std::max(1,a.units);
            const SpeciesInfo& sp2=species[si];
            bool isPred=(sp2.role==Role::Predator);
            Cell ac=grid.sample(a.pos);
            if(sp2.body!=BodyType::Aerial){
                groundAgents++;
                if((ac.mask&tkB(TK::Water))!=0)groundOnWater++;
            }
            AV v{};v.x=a.pos.x;v.y=a.pos.y;
            v.r=sp2.r;v.g=sp2.g;v.b=sp2.b;
            float speedN=fc(vl(a.vel)/(sp2.maxSpd+1e-6f),0,1.6f);
            spHungerSum[(size_t)si]+=a.hunger;
            spEnergySum[(size_t)si]+=a.energy;
            spStaminaSum[(size_t)si]+=a.stamina;
            spSpeedNormSum[(size_t)si]+=speedN;
            spAgeNormSum[(size_t)si]+=a.ageNorm;
            spKillBudgetSum[(size_t)si]+=a.killBudget;
            spChaseFatigueSum[(size_t)si]+=a.chaseFatigue;
            globalHungerSum+=a.hunger;
            globalEnergySum+=a.energy;
            globalStaminaSum+=a.stamina;
            globalAgeNormSum+=a.ageNorm;
            globalKillBudgetSum+=a.killBudget;
            globalChaseFatigueSum+=a.chaseFatigue;
            int stIdx=behaviourStateIndex(a.state);
            spStateCounts[(size_t)si][(size_t)stIdx]++;
            globalStateCounts[(size_t)stIdx]++;
            float lifeDays=std::max(120.0f,sp2.lifespanDays);
            float matN=fc(sp2.maturityDays/lifeDays,0.05f,0.65f);
            float juvenileN=fc((matN-a.ageNorm)/std::max(0.05f,matN),0.0f,1.0f);
            float seniorN=fc((a.ageNorm-0.78f)/0.22f,0.0f,1.0f);
            float pulse=1.0f+0.20f*speedN+0.14f*a.hunger;
            v.a=0.90f+0.08f*speedN;
            v.sz=(isPred?ps*2.2f:ps)*pulse;
            if(!isPred){
                float repN=fc(log2f((float)std::max(1,a.units)+1.0f)/5.0f,0.0f,1.0f);
                v.sz*=fl(1.0f,1.32f,repN);
            }
            v.sz*=fc(1.0f-0.20f*juvenileN-0.12f*seniorN,0.62f,1.05f);
            v.r=fc(v.r+0.25f*a.hunger,0,1);
            v.g=fc(v.g-0.20f*a.hunger,0,1);
            v.a*=fl(0.45f,1,a.stamina);
            float ang=atan2f(a.vel.y,a.vel.x);
            if(!std::isfinite(ang))ang=0.0f;
            v.ang=ang;
            float st=0.35f;
            switch(a.state){
            case BehaviourState::Rest: st=0.05f; break;
            case BehaviourState::Forage: st=0.28f; break;
            case BehaviourState::Transit: st=0.52f; break;
            case BehaviourState::Hunt: st=0.96f; break;
            case BehaviourState::Evade: st=0.82f; break;
            }
            if(isPred)st=fc(st+0.08f,0.0f,1.0f);
            v.st=st;
            if(av.size()<agentCapacity)av.push_back(v);
            Vec2 d=vl2(a.vel)>1e-12f?vn(a.vel):Vec2(cosf(ang),sinf(ang));
            int trails=isPred?2:1;
            for(int ti=1;ti<=trails;ti++){
                if(av.size()>=agentCapacity)break;
                AV t=v;
                float f=(float)ti/(float)trails;
                t.x=fc(a.pos.x-d.x*(0.0065f+0.0045f*ti),0.0f,1.0f);
                t.y=fc(a.pos.y-d.y*(0.0065f+0.0045f*ti),0.0f,1.0f);
                t.a*=fl(0.40f,0.22f,f);
                t.sz*=fl(0.74f,0.48f,f);
                t.st=fc(v.st-0.20f*f,0.0f,1.0f);
                av.push_back(t);
            }
        }

        int globalPredAgents=0,globalPredPop=0,globalPreyAgents=0,globalPreyPop=0;
        for(int si=0;si<(int)species.size();si++){
            if(species[(size_t)si].role==Role::Predator){
                globalPredAgents+=liveCounts[(size_t)si];
                globalPredPop+=liveRepresented[(size_t)si];
            }else{
                globalPreyAgents+=liveCounts[(size_t)si];
                globalPreyPop+=liveRepresented[(size_t)si];
            }
        }

        auto meanOrZero=[](double sum,int n){return n>0?sum/(double)n:0.0;};
        double globalMeanHunger=meanOrZero(globalHungerSum,totalLiveAgents);
        double globalMeanEnergy=meanOrZero(globalEnergySum,totalLiveAgents);
        double globalMeanStamina=meanOrZero(globalStaminaSum,totalLiveAgents);
        double globalMeanAge=meanOrZero(globalAgeNormSum,totalLiveAgents);
        double globalMeanKillBudget=meanOrZero(globalKillBudgetSum,totalLiveAgents);
        double globalMeanChaseFatigue=meanOrZero(globalChaseFatigueSum,totalLiveAgents);
        double meanCalPred=0.0,meanCalHome=0.0,meanTargetKills=0.0,meanKillBudgetPerDay=0.0;
        double meanAttackInterval=0.0,meanTraitConf=0.0,meanRuntimeConf=0.0;
        for(const auto& sp2:species){
            meanCalPred+=sp2.calibrPred;
            meanCalHome+=sp2.calibrHome;
            meanTargetKills+=sp2.targetKillsPerDay;
            meanKillBudgetPerDay+=sp2.killBudgetPerDay;
            meanAttackInterval+=sp2.attackIntervalSec;
            meanTraitConf+=sp2.traitConfidence;
            meanRuntimeConf+=speciesRuntimeConfidence(sp2);
        }
        if(!species.empty()){
            double inv=1.0/(double)species.size();
            meanCalPred*=inv;
            meanCalHome*=inv;
            meanTargetKills*=inv;
            meanKillBudgetPerDay*=inv;
            meanAttackInterval*=inv;
            meanTraitConf*=inv;
            meanRuntimeConf*=inv;
        }
        if(totalLogged&&baselinePopRef<0.0)baselinePopRef=(double)totalLivePop;
        const RealismBenchmarkProfile& realismBench=runBenchmark;
        float popScore=0.72f;
        if(baselinePopRef>1.0){
            double drift=fabs((double)totalLivePop-baselinePopRef)/baselinePopRef;
            popScore=fc(1.0f-(float)(drift/std::max(0.08f,realismBench.popDriftSoft)),0.0f,1.0f);
        }
        double detRateTotal=metricsTotal.detectAttempts>1e-6
                           ?metricsTotal.detectHits/metricsTotal.detectAttempts
                           :hudDetRate;
        double killRateTotal=metricsTotal.predAttempts>1e-6
                            ?metricsTotal.predKills/metricsTotal.predAttempts
                            :hudKillRate;
        float detectScore=bandScore((float)detRateTotal,
                                    realismBench.detectGoodLo,realismBench.detectGoodHi,
                                    realismBench.detectSoftLo,realismBench.detectSoftHi);
        float killScore=metricsTotal.predAttempts<20.0?0.65f
                       :bandScore((float)killRateTotal,
                                  realismBench.killGoodLo,realismBench.killGoodHi,
                                  realismBench.killSoftLo,realismBench.killSoftHi);
        float simDays=std::max(1e-4f,simClockSec/86400.0f);
        float observedKpd=(float)(metricsTotal.predKills/(simDays*std::max(1,globalPredAgents)));
        float targetKpdSpecies=0.22f;int predSpecN=0;
        for(const auto& sp2:species){
            if(sp2.role!=Role::Predator)continue;
            targetKpdSpecies+=std::max(0.05f,sp2.targetKillsPerDay);
            predSpecN++;
        }
        if(predSpecN>0)targetKpdSpecies/=predSpecN;
        float targetKpd=predSpecN>0?fl(realismBench.predatorKpdRef,targetKpdSpecies,0.65f)
                                   :realismBench.predatorKpdRef;
        float predRateScore=simClockSec<180.0f?0.62f:ratioClosenessScore(observedKpd+0.03f,targetKpd+0.03f);
        float conditionScore=(bandScore((float)globalMeanEnergy,0.35f,0.90f,0.08f,1.0f)
                             +bandScore((float)globalMeanHunger,0.12f,0.78f,0.0f,1.0f)
                             +bandScore((float)globalMeanStamina,0.28f,0.95f,0.03f,1.0f))/3.0f;
        float habitatScore=0.72f;
        if(groundAgents>0){
            float mismatch=(float)groundOnWater/(float)groundAgents;
            habitatScore=fc(1.0f-mismatch/0.25f,0.0f,1.0f);
        }
        float confidenceScore=fc((float)meanRuntimeConf,0.0f,1.0f);
        float realismRaw=0.18f*detectScore+0.16f*killScore+0.18f*predRateScore
                        +0.18f*conditionScore+0.14f*habitatScore+0.08f*popScore
                        +0.08f*confidenceScore;
        realismDetect=detectScore;
        realismKill=killScore;
        realismPredRate=predRateScore;
        realismCond=conditionScore;
        realismHabitat=habitatScore;
        realismPop=popScore;
        realismConf=confidenceScore;
        realismScore=fc(fl(realismScore,realismRaw,0.12f),0.0f,1.0f);
        {
            int pct=(int)std::round(realismScore*100.0f);
            realismCell="REALISM "+std::to_string(pct)+"%";
        }

        if(exporter.enabled&&(exportInitialPending||simClockSec>=nextExportSimSec)){
            auto buildVals=[&](int rowLiveAgents,int rowLivePop,
                               double rowMeanHunger,double rowMeanEnergy,double rowMeanStamina,
                               double rowMeanAge,
                               double rowMeanKillBudget,double rowMeanChaseFatigue,
                               double rowCalPred,double rowCalHome,double rowTargetKills,
                               double rowKillBudgetPerDay,double rowAttackInterval,
                               double rowTraitConf,double rowRuntimeConf,
                               double entityUnits,double entityPosX,double entityPosY,
                               double entityTcFood,double entityTcCover,double entityTcRisk,
                               double entityTcWater,double entityTcHuman,double entityTcSlope){
                std::vector<double> vals;
                vals.reserve(exporter.numericCols.size());
                vals.push_back(simClockSec);
                vals.push_back(fmodf(simClockSec/86400.0f,1.0f));
                vals.push_back(timeScale);
                vals.push_back(effectiveScale);
                vals.push_back(totalLiveAgents);
                vals.push_back(totalLivePop);
                vals.push_back(globalPredAgents);
                vals.push_back(globalPredPop);
                vals.push_back(globalPreyAgents);
                vals.push_back(globalPreyPop);
                vals.push_back(rowLiveAgents);
                vals.push_back(rowLivePop);
                vals.push_back(rowMeanHunger);
                vals.push_back(rowMeanEnergy);
                vals.push_back(rowMeanStamina);
                vals.push_back(rowMeanAge);
                vals.push_back(rowMeanKillBudget);
                vals.push_back(rowMeanChaseFatigue);
                vals.push_back(rowCalPred);
                vals.push_back(rowCalHome);
                vals.push_back(rowTargetKills);
                vals.push_back(rowKillBudgetPerDay);
                vals.push_back(rowAttackInterval);
                vals.push_back(rowTraitConf);
                vals.push_back(rowRuntimeConf);
                vals.push_back((double)demoBirthsTotal);
                vals.push_back((double)demoDeathsTotal);
                vals.push_back((double)demoExpiredTotal);
                vals.push_back(metricsTotal.detectAttempts);
                vals.push_back(metricsTotal.detectHits);
                vals.push_back(metricsTotal.predAttempts);
                vals.push_back(metricsTotal.predKills);
                vals.push_back(hudDetRate);
                vals.push_back(hudKillRate);
                vals.push_back(realismScore);
                vals.push_back(exporter.terrain.water);
                vals.push_back(exporter.terrain.wet);
                vals.push_back(exporter.terrain.forest);
                vals.push_back(exporter.terrain.grass);
                vals.push_back(exporter.terrain.park);
                vals.push_back(exporter.terrain.farm);
                vals.push_back(exporter.terrain.urban);
                vals.push_back(exporter.terrain.road);
                vals.push_back(exporter.terrain.river);
                vals.push_back(exporter.env.season);
                vals.push_back(exporter.env.productivity);
                vals.push_back(exporter.env.riverFrac);
                vals.push_back(exporter.env.weather.tempC);
                vals.push_back(exporter.env.weather.precipMm);
                vals.push_back(exporter.env.weather.windMs);
                vals.push_back(exporter.env.elev.ok?exporter.env.elev.meanM:0.0);
                vals.push_back(exporter.env.elev.ok?exporter.env.elev.reliefM:0.0);
                vals.push_back(exporter.benchmark.detectGoodLo);
                vals.push_back(exporter.benchmark.detectGoodHi);
                vals.push_back(exporter.benchmark.killGoodLo);
                vals.push_back(exporter.benchmark.killGoodHi);
                vals.push_back(exporter.benchmark.predatorKpdRef);
                vals.push_back(exporter.benchmark.popDriftSoft);
                vals.push_back(entityUnits);
                vals.push_back(entityPosX);
                vals.push_back(entityPosY);
                vals.push_back(entityTcFood);
                vals.push_back(entityTcCover);
                vals.push_back(entityTcRisk);
                vals.push_back(entityTcWater);
                vals.push_back(entityTcHuman);
                vals.push_back(entityTcSlope);
                return vals;
            };

            auto gVals=buildVals(totalLiveAgents,totalLivePop,
                                 globalMeanHunger,globalMeanEnergy,globalMeanStamina,
                                 globalMeanAge,
                                 globalMeanKillBudget,globalMeanChaseFatigue,
                                 meanCalPred,meanCalHome,meanTargetKills,meanKillBudgetPerDay,meanAttackInterval,
                                 meanTraitConf,meanRuntimeConf,
                                 0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0);
            exporter.writeRow(exportSampleIdx,"global",-1,nullptr,gVals);

            for(int si=0;si<(int)species.size();si++){
                int n=liveCounts[(size_t)si];
                const SpeciesInfo& sp2=species[(size_t)si];
                auto sVals=buildVals(liveCounts[(size_t)si],liveRepresented[(size_t)si],
                                     meanOrZero(spHungerSum[(size_t)si],n),
                                     meanOrZero(spEnergySum[(size_t)si],n),
                                     meanOrZero(spStaminaSum[(size_t)si],n),
                                     meanOrZero(spAgeNormSum[(size_t)si],n),
                                     meanOrZero(spKillBudgetSum[(size_t)si],n),
                                     meanOrZero(spChaseFatigueSum[(size_t)si],n),
                                     sp2.calibrPred,sp2.calibrHome,sp2.targetKillsPerDay,
                                     sp2.killBudgetPerDay,sp2.attackIntervalSec,
                                     sp2.traitConfidence,speciesRuntimeConfidence(sp2),
                                     0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0);
                exporter.writeRow(exportSampleIdx,"species",si,&sp2,sVals);
            }
            if(cli.exportAgents){
                for(const auto& a:agents){
                    if(!a.alive)continue;
                    int si=a.spIdx;
                    const SpeciesInfo& sp2=species[(size_t)si];
                    Cell tc=grid.sample(a.pos);
                    auto aVals=buildVals(1,std::max(1,a.units),
                                         a.hunger,a.energy,a.stamina,
                                         a.ageNorm,
                                         a.killBudget,a.chaseFatigue,
                                         sp2.calibrPred,sp2.calibrHome,sp2.targetKillsPerDay,
                                         sp2.killBudgetPerDay,sp2.attackIntervalSec,
                                         sp2.traitConfidence,speciesRuntimeConfidence(sp2),
                                         (double)std::max(1,a.units),a.pos.x,a.pos.y,
                                         tc.food,tc.cover,tc.risk,tc.water,tc.human,tc.slope);
                    exporter.writeRow(exportSampleIdx,"agent",si,&sp2,aVals,(long long)a.id);
                }
            }
            exporter.out.flush();
            exportSampleIdx++;
            exportInitialPending=false;
            nextExportSimSec=simClockSec+(float)exporter.intervalSec;
        }

        glBindBuffer(GL_ARRAY_BUFFER,agVBO);
        if(!av.empty())glBufferSubData(GL_ARRAY_BUFFER,0,(GLsizeiptr)(av.size()*sizeof(AV)),av.data());
        glBindBuffer(GL_ARRAY_BUFFER,0);

        glViewport(0,0,fbw,fbh);
        glClearColor(0.12f,0.16f,0.10f,1);glClear(GL_COLOR_BUFFER_BIT);

        glUseProgram(bgProg);glBindVertexArray(bgVAO);
        glDrawArrays(GL_TRIANGLES,0,(GLsizei)(bgVerts.size()/5));glBindVertexArray(0);
        if(elevContoursReady&&elevContourVAO){
            glUseProgram(elevProg);glBindVertexArray(elevContourVAO);
            glDrawArrays(GL_TRIANGLES,0,(GLsizei)(elevContourVerts.size()/6));
            glBindVertexArray(0);
        }

        glUseProgram(agProg);glBindVertexArray(agVAO);
        glDrawArrays(GL_POINTS,0,(GLsizei)av.size());glBindVertexArray(0);

        float hudMargin=8.0f*uiHud;
        float menuBottom=exportMenuOpen?(exportMenuY+exportMenuH):controlBottom;
        float rightTopLimit=std::max(topBarH+4.0f*uiHud,menuBottom+4.0f*uiHud);
        float terrainPw=194.0f*uiHud,terrainPh=176.0f*uiHud;
        float terrainPx=sw-terrainPw-hudMargin;
        float terrainPy=sh2-terrainPh-hudMargin;
        float popPw=258.0f*uiHud,popTargetH=120.0f*uiHud;
        float popPx=sw-popPw-hudMargin;
        float popGap=8.0f*uiHud;
        float popAvailH=std::max(0.0f,terrainPy-popGap-rightTopLimit);
        float popPh=std::min(popTargetH,popAvailH);
        bool drawPopTrend=popPh>=48.0f*uiHud;
        float popPy=terrainPy-popGap-popPh;

        // ---- species legend (left panel) ----
        {float px=10.0f*uiHud;
         float py=topBarH+8.0f*uiHud;
         float pw=300.0f*uiHud;
         float headerH=20.0f*uiHud;
         float rowH=45.0f*uiHud;
         float maxH=std::max(40.0f*uiHud,sh2-py-hudMargin);
         int rowsVis=(int)species.size();
         if(headerH+rowsVis*rowH>maxH){
             rowsVis=std::max(0,(int)std::floor((maxH-headerH)/std::max(1.0f,rowH)));
         }
         int hidden=(int)species.size()-rowsVis;
         float ph=headerH+rowsVis*rowH+(hidden>0?18.0f*uiHud:0.0f);
         rr.clear();
         rr.addRect(px,py,px+pw,py+ph,sw,sh2,0.06f,0.08f,0.06f,0.82f);
         rr.addRect(px,py,px+pw,py+headerH,sw,sh2,0.05f,0.28f,0.12f,1.0f);
         rr.draw();
         tr.clear();
         tr.addStr("SPECIES",px+6.0f*uiHud,py+3.0f*uiHud,sw,sh2,1,1,1,1.5f);
         for(int si=0;si<rowsVis;si++){
             auto& sp2=species[si];
             float ry=py+headerH+4.0f*uiHud+si*rowH;
             rr.clear();
             rr.addRect(px+6.0f*uiHud,ry+2.0f*uiHud,px+19.0f*uiHud,ry+15.0f*uiHud,sw,sh2,sp2.r,sp2.g,sp2.b,1);
             rr.draw();
             tr.clear();
             std::string name=sp2.commonName.empty()?sp2.scientificName:sp2.commonName;
             if(name.size()>20)name=name.substr(0,20);
             const char* roleStr=sp2.role==Role::Predator?"[PRED]":
                                  sp2.role==Role::Herbivore?"[HERB]":"[OMNI]";
             float rr2=sp2.role==Role::Predator?0.9f:sp2.role==Role::Herbivore?0.4f:0.8f;
             float rg=sp2.role==Role::Predator?0.3f:0.9f;
             float conf=speciesRuntimeConfidence(sp2);
             int confPct=(int)std::round(conf*100.0f);
             float cr=fl(0.90f,0.32f,conf),cg=fl(0.35f,0.90f,conf),cb=0.30f;
             tr.addStr(roleStr,px+22.0f*uiHud,ry+1.0f*uiHud,sw,sh2,rr2,rg,0.2f,1.5f);
             tr.addStr("c"+std::to_string(confPct)+"%",px+pw-102.0f*uiHud,ry+1.0f*uiHud,sw,sh2,cr,cg,cb,1.35f);
             tr.addStr(name,px+22.0f*uiHud,ry+15.0f*uiHud,sw,sh2,sp2.r,sp2.g,sp2.b,1.5f);
             tr.addStr("p"+std::to_string(liveRepresented[si]),
                       px+pw-92.0f*uiHud,ry+15.0f*uiHud,sw,sh2,0.8f,0.88f,0.8f,1.35f);
             tr.addStr("a"+std::to_string(liveCounts[si]),
                       px+pw-46.0f*uiHud,ry+15.0f*uiHud,sw,sh2,0.75f,0.75f,0.75f,1.2f);
             tr.draw();}
         if(hidden>0){
             tr.clear();
             tr.addStr("+"+std::to_string(hidden)+" more",
                       px+8.0f*uiHud,py+ph-14.0f*uiHud,sw,sh2,0.78f,0.84f,0.76f,1.0f);
             tr.draw();
         }}

        // ---- terrain key (bottom right) ----
        {float pw=terrainPw,ph=terrainPh,px=terrainPx,py=terrainPy;
         rr.clear();
         rr.addRect(px,py,px+pw,py+ph,sw,sh2,0.06f,0.08f,0.06f,0.82f);
         rr.addRect(px,py,px+pw,py+18.0f*uiHud,sw,sh2,0.05f,0.28f,0.12f,1.0f);
         rr.draw();
         tr.clear();
         tr.addStr("TERRAIN",px+5.0f*uiHud,py+2.0f*uiHud,sw,sh2,1,1,1,1.5f);
         struct TRow{float r,g,b;const char*n;};
         TRow tr2[]={{0.18f,0.42f,0.72f,"Water"},{0.18f,0.55f,0.68f,"River"},
                     {0.28f,0.52f,0.38f,"Wetland"},{0.08f,0.38f,0.12f,"Forest"},
                     {0.18f,0.52f,0.20f,"Park"},{0.38f,0.65f,0.22f,"Grass"},
                     {0.42f,0.40f,0.40f,"Urban"},{0.55f,0.50f,0.42f,"Road"}};
         for(int i=0;i<8;i++){
             float ry=py+22.0f*uiHud+i*19.0f*uiHud;
             rr.clear();
             rr.addRect(px+5.0f*uiHud,ry,px+17.0f*uiHud,ry+13.0f*uiHud,sw,sh2,tr2[i].r,tr2[i].g,tr2[i].b,1);
             rr.draw();
             tr.clear();
             tr.addStr(tr2[i].n,px+23.0f*uiHud,ry+1.0f*uiHud,sw,sh2,0.85f,0.85f,0.85f,1.5f);
             tr.draw();}}

        // ---- population trend chart ----
        if(drawPopTrend){float pw=popPw,ph=popPh,px=popPx,py=popPy;
         rr.clear();
         rr.addRect(px,py,px+pw,py+ph,sw,sh2,0.06f,0.08f,0.06f,0.82f);
         rr.addRect(px,py,px+pw,py+18.0f*uiHud,sw,sh2,0.05f,0.28f,0.12f,1.0f);
         rr.draw();
         tr.clear();
         tr.addStr("POP TREND",px+5.0f*uiHud,py+2.0f*uiHud,sw,sh2,1,1,1,1.35f);
         tr.draw();
         if(!popHistory.empty()){
             float chartX=px+6.0f*uiHud,chartY=py+24.0f*uiHud,chartW=pw-12.0f*uiHud,chartH=ph-30.0f*uiHud;
             float mx=1.0f;
             for(float v:popHistory)mx=std::max(mx,v);
             for(float v:predPopHistory)mx=std::max(mx,v);
             int n=(int)popHistory.size();
             float bw=std::max(1.0f,chartW/std::max(1,n));
             rr.clear();
             for(int i=0;i<n;i++){
                 float x0=chartX+i*bw;
                 float y0=chartY+chartH*(1.0f-fc(popHistory[(size_t)i]/mx,0.0f,1.0f));
                 rr.addRect(x0,y0,x0+bw*0.92f,chartY+chartH,sw,sh2,0.28f,0.68f,0.30f,0.88f);
                 float yp=chartY+chartH*(1.0f-fc(predPopHistory[(size_t)i]/mx,0.0f,1.0f));
                 rr.addRect(x0,yp,x0+bw*0.92f,yp+2.0f*uiHud,sw,sh2,0.86f,0.48f,0.22f,0.95f);
             }
             rr.draw();
         }
         tr.clear();
         tr.addStr("green total  orange predator",px+8.0f*uiHud,py+ph-12.0f*uiHud,sw,sh2,0.76f,0.82f,0.76f,0.95f);
         tr.draw();}

        // ---- top status bar ----
        {rr.clear();
         rr.addRect(0,0,sw,topBarH,sw,sh2,0.05f,0.07f,0.05f,0.88f);
         rr.draw();
         tr.clear();
         int densDoneNow=densityDone.load(std::memory_order_relaxed);
         int spawnedNow=0;for(uint8_t f:spawnedSpecies)if(f)spawnedNow++;
         std::ostringstream ss;
         ss<<lr.place<<"   "<<(int)round(timeScale)<<"x set"
           <<"   "<<(int)round(effectiveScale)<<"x eff"<<(simStepCapped?"*":"")
           <<"   pop:"<<totalLivePop<<" dots:"<<totalLiveAgents
           <<"   LOAD:"<<densDoneNow<<"/"<<species.size()
           <<" SP:"<<spawnedNow<<"/"<<species.size()
           <<"   "<<metricsHud
           <<"   "<<(terrainAvailable?"TERRAIN:LIVE  ":"TERRAIN:N/A  ")
           <<"   "<<(elevContoursReady?("ELEV:LINES "+std::to_string(elevContourCount)
                                        +" @"+std::to_string((int)std::round(elevContourStepM))+"m  ")
                                      :"ELEV:N/A  ")
           <<"   "<<(exporter.enabled?"CSV:ON  ":"")
           <<"   "<<(paused?"PAUSED  ":"")
           <<"SPACE=pause  UP/DOWN=speed  X=export menu  F9=return  ESC=quit";
         float statusX=6.0f*uiHud;
         float statusRight=std::max(statusX+20.0f*uiHud,returnBtnX-8.0f*uiHud);
         float charW=6.0f*(1.5f*textMul);
         int maxChars=(int)std::max(12.0f,(statusRight-statusX)/std::max(1.0f,charW));
         tr.addStr(asciiClip(ss.str(),(size_t)maxChars),statusX,4.0f*uiHud,sw,sh2,0.80f,0.90f,0.80f,1.5f);
         tr.draw();}

        // ---- return button ----
        {float r=returnBtnHot?0.22f:0.14f;
         float g=returnBtnHot?0.38f:0.20f;
         float b=returnBtnHot?0.18f:0.12f;
         rr.clear();
         rr.addRect(returnBtnX,returnBtnY,returnBtnX+returnBtnW,returnBtnY+returnBtnH,sw,sh2,r,g,b,0.96f);
         rr.draw();
         tr.clear();
         tr.addStr("RETURN",returnBtnX+8.0f*uiHud,returnBtnY+4.0f*uiHud,sw,sh2,0.96f,0.97f,0.92f,1.1f);
         tr.addStr("F9",returnBtnX+returnBtnW-24.0f*uiHud,returnBtnY+4.0f*uiHud,sw,sh2,0.84f,0.92f,0.82f,1.0f);
         tr.draw();}

        // ---- export button ----
        {float r=exporter.enabled?0.22f:(exportBtnHot?0.20f:0.15f);
         float g=exporter.enabled?0.52f:(exportBtnHot?0.44f:0.30f);
         float b=exporter.enabled?0.24f:(exportBtnHot?0.24f:0.18f);
         rr.clear();
         rr.addRect(exportBtnX,exportBtnY,exportBtnX+exportBtnW,exportBtnY+exportBtnH,sw,sh2,r,g,b,0.96f);
         rr.draw();
         tr.clear();
         tr.addStr("EXPORT MENU",exportBtnX+6.0f*uiHud,exportBtnY+4.0f*uiHud,sw,sh2,0.96f,0.98f,0.94f,1.1f);
         tr.addStr("X",exportBtnX+exportBtnW-11.0f*uiHud,exportBtnY+4.0f*uiHud,sw,sh2,0.90f,0.96f,0.88f,1.1f);
         tr.draw();}
        // ---- export menu ----
        if(exportMenuOpen){
            rr.clear();
            rr.addRect(exportMenuX,exportMenuY,exportMenuX+exportMenuW,exportMenuY+exportMenuH,sw,sh2,0.07f,0.10f,0.08f,0.96f);
            rr.addRect(exportMenuX+exportMenuPad,exportMenuY+exportMenuPad,
                       exportMenuX+exportMenuW-exportMenuPad,exportMenuY+exportMenuPad+exportMenuRowH,
                       sw,sh2,csvOptHot?0.20f:0.13f,csvOptHot?0.36f:0.20f,csvOptHot?0.22f:0.15f,0.98f);
            rr.addRect(exportMenuX+exportMenuPad,exportMenuY+exportMenuPad+exportMenuRowH,
                       exportMenuX+exportMenuW-exportMenuPad,exportMenuY+exportMenuPad+exportMenuRowH*2.0f,
                       sw,sh2,pdfOptHot?0.20f:0.13f,pdfOptHot?0.36f:0.20f,pdfOptHot?0.22f:0.15f,0.98f);
            rr.draw();
            tr.clear();
            tr.addStr(exporter.enabled?"C  Stop CSV Stream":"C  Start CSV Stream",
                      exportMenuX+9.0f*uiHud,exportMenuY+7.0f*uiHud,sw,sh2,0.94f,0.96f,0.90f,0.98f);
            tr.addStr("P  Export PDF Report",
                      exportMenuX+9.0f*uiHud,exportMenuY+7.0f*uiHud+exportMenuRowH,sw,sh2,0.94f,0.96f,0.90f,0.98f);
            tr.draw();
        }
        if(!exportUiStatus.empty()){
            float statusX=std::max(8.0f*uiHud,exportBtnX-156.0f*uiHud);
            float statusY=std::max(controlBottom+4.0f*uiHud,
                                   (exportMenuOpen?exportMenuY+exportMenuH+4.0f*uiHud
                                                  :controlBottom+4.0f*uiHud));
            if(statusY+12.0f*uiHud>popPy-2.0f*uiHud)statusY=std::max(controlBottom+4.0f*uiHud,popPy-14.0f*uiHud);
            tr.clear();
            tr.addStr(asciiClip(exportUiStatus,40),statusX,statusY,
                      sw,sh2,0.90f,0.90f,0.78f,0.90f);
            tr.draw();
        }
        // ---- realism score cell ----
        {float y=realismCellY;
         float r=fl(0.62f,0.20f,realismScore);
         float g=fl(0.24f,0.60f,realismScore);
         float b=fl(0.18f,0.24f,realismScore);
         rr.clear();
         rr.addRect(exportBtnX,y,exportBtnX+exportBtnW,y+realismCellH,sw,sh2,r,g,b,0.94f);
         rr.draw();
         tr.clear();
         tr.addStr(realismCell,exportBtnX+6.0f*uiHud,y+4.0f*uiHud,sw,sh2,0.98f,0.98f,0.94f,1.05f);
         tr.draw();}
        // ---- realism breakdown ----
        {float x=realismBreakX,y=realismBreakY,w=realismBreakW,h=realismBreakH;
         rr.clear();
         rr.addRect(x,y,x+w,y+h,sw,sh2,0.08f,0.10f,0.08f,0.86f);
         rr.draw();
         tr.clear();
         std::ostringstream os;
         os<<std::fixed<<std::setprecision(0);
         tr.addStr("REALISM BREAKDOWN",x+5.0f*uiHud,y+3.0f*uiHud,sw,sh2,0.90f,0.96f,0.88f,0.94f);
         os<<"D "<<realismDetect*100<<"  K "<<realismKill*100<<"  P "<<realismPredRate*100;
         tr.addStr(os.str(),x+5.0f*uiHud,y+18.0f*uiHud,sw,sh2,0.78f,0.86f,0.80f,0.92f);
         os.str("");os.clear();
         os<<"C "<<realismCond*100<<"  H "<<realismHabitat*100<<"  Pop "<<realismPop*100;
         tr.addStr(os.str(),x+5.0f*uiHud,y+33.0f*uiHud,sw,sh2,0.78f,0.86f,0.80f,0.92f);
         os.str("");os.clear();
         os<<"Conf "<<realismConf*100;
         tr.addStr(os.str(),x+5.0f*uiHud,y+48.0f*uiHud,sw,sh2,0.78f,0.86f,0.80f,0.92f);
         tr.draw();}

        glfwSwapBuffers(win);

        accT+=rawDt;frames++;
        if(accT>1.0){
            double fps=frames/accT;frames=0;accT=0;
            popHistory.push_back((float)totalLivePop);
            predPopHistory.push_back((float)globalPredPop);
            if(popHistory.size()>popHistoryMax)popHistory.erase(popHistory.begin());
            if(predPopHistory.size()>popHistoryMax)predPopHistory.erase(predPopHistory.begin());
            int densDoneNow=densityDone.load(std::memory_order_relaxed);
            int spawnedNow=0;for(uint8_t f:spawnedSpecies)if(f)spawnedNow++;
            SimMetrics metricsWindow=simMetricsDiff(metricsTotal,metricsHudPrev);
            metricsHudPrev=metricsTotal;
            double detRate=metricsWindow.detectAttempts>1e-6
                           ?metricsWindow.detectHits/metricsWindow.detectAttempts:0.0;
            double killRate=metricsWindow.predAttempts>1e-6
                            ?metricsWindow.predKills/metricsWindow.predAttempts:0.0;
            double turnDeg=metricsWindow.turnSamples>1e-6
                           ?metricsWindow.turnDegSum/metricsWindow.turnSamples:0.0;
            double spdNorm=metricsWindow.speedSamples>1e-6
                           ?metricsWindow.speedNormSum/metricsWindow.speedSamples:0.0;
            hudDetRate=detRate;
            hudKillRate=killRate;
            double confMean=0.0;
            for(const auto& sp:species)confMean+=speciesRuntimeConfidence(sp);
            confMean=species.empty()?0.0:confMean/(double)species.size();
            {
                std::ostringstream m;
                m<<std::fixed<<std::setprecision(0)
                 <<"det "<<detRate*100.0<<"%  kill "<<killRate*100.0<<"%  "
                 <<"turn "<<turnDeg<<"deg  "
                 <<std::setprecision(2)<<"speed "<<spdNorm
                 <<std::setprecision(0)<<"  conf "<<confMean*100.0<<"%";
                metricsHud=m.str();
            }
            metricsWindow=SimMetrics{};
            std::ostringstream t;
            t<<lr.place<<" | "<<(int)round(fps)<<" fps | "
             <<(int)round(timeScale)<<"x set | "<<(int)round(effectiveScale)<<"x eff"
             <<(simStepCapped?"*":"")<<" | "<<totalLiveAgents<<" dots/"<<totalLivePop<<" pop"
             <<" | load "<<densDoneNow<<"/"<<species.size()
             <<" | spawn "<<spawnedNow<<"/"<<species.size()
             <<" | "<<metricsHud
             <<(elevContoursReady?(" | elev lines "+std::to_string(elevContourCount)
                                   +" @"+std::to_string((int)std::round(elevContourStepM))+"m")
                                 :" | elev n/a")
             <<(terrainAvailable?" | terrain ok":" | terrain n/a")
             <<(paused?" | PAUSED":"");
            glfwSetWindowTitle(win,t.str().c_str());}}

    cancelDensityWorkers.store(true,std::memory_order_relaxed);
    for(auto& t:densityWorkers)if(t.joinable())t.join();
    for(auto& f:refreshTasks)if(f.valid())f.wait();

    glDeleteBuffers(1,&bgVBO);glDeleteVertexArrays(1,&bgVAO);
    if(elevContourVBO)glDeleteBuffers(1,&elevContourVBO);
    if(elevContourVAO)glDeleteVertexArrays(1,&elevContourVAO);
    glDeleteBuffers(1,&agVBO);glDeleteVertexArrays(1,&agVAO);
    glDeleteProgram(bgProg);glDeleteProgram(elevProg);glDeleteProgram(agProg);
    if(!returnToLauncher||glfwWindowShouldClose(win))break;
    }
    glfwDestroyWindow(win);glfwTerminate();
    curl_global_cleanup();
    return 0;}
