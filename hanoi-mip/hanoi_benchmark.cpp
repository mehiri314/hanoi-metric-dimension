// Hanoi MIP benchmark: disc-position formulations versus an independent
// exact state-space Dijkstra solver. C++17, Gurobi 13 C API (no C++ wrapper).
// Copyright (c) 2026. Research prototype. See README.md.
// Build with /DHANOI_NO_GUROBI to test the reference solver without Gurobi.
#include <algorithm>
#include <climits>
#include <random>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <queue>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>
#ifndef HANOI_NO_GUROBI
#include "gurobi_c.h"
#endif

using namespace std;
using Clock = chrono::steady_clock;
static constexpr double EPS=1e-7;
static constexpr double INF=1e100;
struct Move { int d,u,v; };
struct Instance {
  string name, family; int n=0,p=0;
  vector<int> initial, final, goalPegs, heights;
  vector<vector<int>> eligible; // allowed pegs for each disc
  vector<double> mass, massCapacity;
  vector<vector<pair<int,int>>> arcs;  // one directed move graph PER disc (index 0 is smallest)
  vector<vector<vector<double>>> cost; // cost[d][u][v]
  vector<vector<int>> forbidden; // excluded regular states (optional)
};
struct Reference {
  bool evaluated=false, reachable=false;
  double value=INF, elapsed=0;
  int steps=0, visited=0;
  vector<Move> path;
};
struct Params {
  string mode="smoke", outfile="results.csv", onlyVariants="all", caseFilter="", horizonPolicy="independent";
  double timelimit=120, lpTimeLimit=30; int slack=0, projectionMax=3;
  vector<int> seeds={1};
  bool verbose=false;
};

static void require(bool ok, const string& msg) { if(!ok)throw runtime_error(msg); }
static double secs(Clock::time_point begin){return chrono::duration<double>(Clock::now()-begin).count();}
static string quote(const string& s){string o="\"";for(char c:s){if(c=='\"')o+="\"\"";else o+=c;}return o+"\"";}
static string fmt(double x){if(!isfinite(x)||fabs(x)>1e90)return "";ostringstream a;a<<setprecision(11)<<x;return a.str();}
static bool arc_exists(const Instance& I,int d,int u,int v){for(auto[a,b]:I.arcs[d])if(a==u&&b==v)return true;return false;}
static uint64_t integer_power(int p,int n){uint64_t v=1; for(int k=0;k<n;++k){if(v>UINT64_MAX/(unsigned)p)throw runtime_error("p^n overflow");v*=p;}return v;}
static bool is_perfect(const vector<int>& a){return !a.empty()&&all_of(a.begin(),a.end(),[&](int q){return q==a.front();});}
static bool unrestricted_capacity(const Instance& I){for(int r=0;r<I.p;++r){if(I.heights[r]<I.n)return false;
  if(I.massCapacity[r]+EPS<accumulate(I.mass.begin(),I.mass.end(),0.0))return false;}
  return true;
}
static bool all_discs_same_graph(const Instance& I){for(int d=1;d<I.n;++d)if(I.arcs[d]!=I.arcs[0])return false;return true;}
static bool complete_graph(const Instance& I){for(int d=0;d<I.n;++d)for(int u=0;u<I.p;++u)for(int v=0;v<I.p;++v)if(u!=v&&!arc_exists(I,d,u,v))return false;return true;}
static bool all_unit_cost(const Instance& I){for(int d=0;d<I.n;++d)for(auto[u,v]:I.arcs[d])if(fabs(I.cost[d][u][v]-1)>EPS)return false;return true;}
static void validate_input(const Instance& I){
  require(I.n>=1&&I.p>=3&&I.n<=15&&I.p<=6,"unsupported dimensions");
  require((int)I.initial.size()==I.n&& (int)I.final.size()==I.n,"bad endpoint size");
  require((int)I.arcs.size()==I.n&&(int)I.cost.size()==I.n,"bad arc or cost dimension");
  require((int)I.mass.size()==I.n&&(int)I.heights.size()==I.p&&(int)I.massCapacity.size()==I.p,"bad capacity arrays");
  require((int)I.eligible.size()==I.n,"bad eligible-peg set sizes");
  for(int d=0;d<I.n;++d){require(I.initial[d]>=0&&I.initial[d]<I.p&&I.final[d]>=0&&I.final[d]<I.p,"bad peg label");
    require(!I.eligible[d].empty(),"no eligible peg for a disc");
    for(int r:I.eligible[d])require(r>=0&&r<I.p,"invalid eligible peg");
    for(auto[u,v]:I.arcs[d]) {require(u>=0&&v>=0&&u<I.p&&v<I.p&&u!=v,"invalid move arc");
      require(I.cost[d][u][v]>=0&&isfinite(I.cost[d][u][v]),"negative/nonfinite movement cost");}
  }
  for(int r:I.goalPegs)require(r>=0&&r<I.p,"bad target peg");
  for(const auto& f:I.forbidden){require((int)f.size()==I.n,"bad forbidden state dimension");
    for(int r:f)require(r>=0&&r<I.p,"bad forbidden peg");}
}
static bool valid_state(const Instance& I,const vector<int>& x){
  vector<int> ct(I.p,0);vector<double> m(I.p,0.0);
  for(int d=0;d<I.n;++d){if(x[d]<0||x[d]>=I.p||find(I.eligible[d].begin(),I.eligible[d].end(),x[d])==I.eligible[d].end())return false;ct[x[d]]++;m[x[d]]+=I.mass[d];}
  for(int r=0;r<I.p;++r)if(ct[r]>I.heights[r]||m[r]>I.massCapacity[r]+EPS)return false;
  for(const auto& f:I.forbidden)if(x==f)return false;
  return true;
}
static bool is_goal(const Instance& I,const vector<int>& x){
  if(!I.goalPegs.empty()){
    for(int r:I.goalPegs)if(all_of(x.begin(),x.end(),[&](int q){return q==r;}))return true;
    return false;
  }
  return x==I.final;
}
static uint64_t encode(const vector<int>& x,int p){uint64_t a=0,base=1;for(int d=0;d<(int)x.size();++d){a+=(uint64_t)x[d]*base;base*=p;}return a;}
static vector<int> decode(uint64_t a,int n,int p){vector<int> x(n);for(int d=0;d<n;++d){x[d]=(int)(a%p);a/=p;}return x;}
static void verify_path(const Instance& I,const vector<Move>& path,double target){
  vector<int> s=I.initial;
  require(valid_state(I,s),"initial capacity violated");
  double cost=0;
  for(auto m:path){require(m.d>=0&&m.d<I.n&&m.u==s[m.d]&&arc_exists(I,m.d,m.u,m.v),"invalid reconstructed move");
    for(int b=0;b<m.d;++b)require(s[b]!=m.u&&s[b]!=m.v,"stack rule violated");
    s[m.d]=m.v;require(valid_state(I,s),"capacity violated during sequence");cost+=I.cost[m.d][m.u][m.v];
  }
  require(is_goal(I,s),"terminal condition violated");
  require(fabs(cost-target)<1e-5*(1+fabs(target)),"objective does not equal path cost");
}
static Reference dijkstra(const Instance& I,uint64_t max_states=1000000){
  Reference out;auto start=Clock::now();const uint64_t N=integer_power(I.p,I.n);
  if(N>max_states){out.elapsed=secs(start);return out;}
  out.evaluated=true;
  if(!valid_state(I,I.initial)){out.elapsed=secs(start);return out;}
  const uint64_t src=encode(I.initial,I.p);
  vector<double> distance(N,INF);
  struct Parent{uint64_t prev=0;Move m{-1,-1,-1};};
  vector<Parent> par(N);
  using Item=pair<double,uint64_t>;priority_queue<Item,vector<Item>,greater<Item>> pq;
  distance[src]=0;pq.push({0,src});
  while(!pq.empty()){
    auto [z,key]=pq.top();pq.pop();if(z>distance[key]+1e-9)continue;
    ++out.visited;
    vector<int> s=decode(key,I.n,I.p);
    if(is_goal(I,s)){
      out.reachable=true;out.value=z;
      vector<Move> reversed;
      while(key!=src){auto pm=par[key];require(pm.m.d>=0,"broken predecessor chain");reversed.push_back(pm.m);key=pm.prev;}
      reverse(reversed.begin(),reversed.end());out.path=move(reversed);out.steps=(int)out.path.size();
      verify_path(I,out.path,z);break;
    }
    for(int d=0;d<I.n;++d){int u=s[d];
      bool top=true;for(int b=0;b<d;++b)if(s[b]==u){top=false;break;}
      if(!top)continue;
      for(auto[a,v]:I.arcs[d]){if(a!=u)continue;
        bool can=true;for(int b=0;b<d;++b)if(s[b]==v){can=false;break;}
        if(!can)continue;
        s[d]=v;
        if(valid_state(I,s)){
          uint64_t next=encode(s,I.p);double nz=z+I.cost[d][u][v];
          if(nz+1e-9<distance[next]){distance[next]=nz;par[next]={key,{d,u,v}};pq.push({nz,next});}
        }
        s[d]=u;
      }
    }
  }
  out.elapsed=secs(start);return out;
}

static vector<pair<int,int>> edges_complete(int p){vector<pair<int,int>> e;for(int u=0;u<p;++u)for(int v=0;v<p;++v)if(u!=v)e.push_back({u,v});return e;}
static vector<pair<int,int>> edges_linear(int p){vector<pair<int,int>> e;for(int r=0;r<p-1;++r){e.push_back({r,r+1});e.push_back({r+1,r});}return e;}
static vector<pair<int,int>> edges_cyclic(int p){vector<pair<int,int>> e;for(int r=0;r<p;++r)e.push_back({r,(r+1)%p});return e;}
static vector<pair<int,int>> edges_star(int p){vector<pair<int,int>> e;for(int r=1;r<p;++r){e.push_back({0,r});e.push_back({r,0});}return e;}
static Instance make_instance(string family,int n,int p=3){
  Instance I;I.family=family;I.n=n;I.p=p;I.name=family+"_p"+to_string(p)+"_n"+to_string(n);
  I.initial=vector<int>(n,0);I.final=vector<int>(n,p-1);
  I.arcs.assign(n,edges_complete(p));I.mass.resize(n);
  I.eligible.assign(n,{});for(int d=0;d<n;++d)for(int r=0;r<p;++r)I.eligible[d].push_back(r);
  for(int d=0;d<n;++d)I.mass[d]=d+1;
  I.heights=vector<int>(p,n);
  I.massCapacity=vector<double>(p,accumulate(I.mass.begin(),I.mass.end(),0.0));
  I.cost=vector<vector<vector<double>>>(n,vector<vector<double>>(p,vector<double>(p,1.0)));
  if(family=="linear")I.arcs.assign(n,edges_linear(p));
  else if(family=="cyclic")I.arcs.assign(n,edges_cyclic(p));
  else if(family=="star")I.arcs.assign(n,edges_star(p));
  else if(family=="hybrid"){
    I.arcs.assign(n,edges_complete(p));for(int d=0;d<n;++d)if(d%2==1)I.arcs[d]=edges_linear(p);
  }
  else if(family=="weighted"){
    for(int d=0;d<n;++d)for(int u=0;u<p;++u)for(int v=0;v<p;++v)if(u!=v)
      I.cost[d][u][v]=(d+1)*(1+abs(u-v)+(u==0&&v==p-1?2:0));
  }
  else if(family=="eligibility"){
    // The largest disc may not use the middle peg. Start and target remain admissible.
    if(p>=3)I.eligible[n-1].erase(remove(I.eligible[n-1].begin(),I.eligible[n-1].end(),1),I.eligible[n-1].end());
  }
  else if(family=="capacity"){
    for(int r=1;r<p-1;++r){I.heights[r]=max(1,n-1);I.massCapacity[r]=max(1.0,I.massCapacity[r]-1.0);}
  }
  else if(family=="ambiguous"){
    I.goalPegs={1,p-1};I.final.assign(n,p-1);
  }
  else if(family=="arbitrary"){
    for(int d=0;d<n;++d)I.initial[d]=(2*d+1)%p;
    for(int d=0;d<n;++d)I.final[d]=(d+2)%p;
  }
  else if(family=="combo_weighted_cyclic"){
    I.arcs.assign(n,edges_cyclic(p));
    for(int d=0;d<n;++d)for(int u=0;u<p;++u)for(int v=0;v<p;++v)if(u!=v)
      I.cost[d][u][v]=(d+1)*(1+(u+v)%3);
  }
  else if(family=="combo_hybrid_capacity"){
    I.arcs.assign(n,edges_complete(p));
    for(int d=0;d<n;++d)if(d%2==1)I.arcs[d]=edges_linear(p);
    for(int r=1;r<p-1;++r)I.heights[r]=max(1,n-1);
  }
  else if(family=="combo_weighted_eligibility"){
    for(int d=0;d<n;++d){I.eligible[d].clear();
      // Pegs 0 and p-1 are neutral, intermediate pegs are parity-specific.
      I.eligible[d]={0,p-1,(d%2==0?1:2)};
    }
    for(int d=0;d<n;++d)for(int u=0;u<p;++u)for(int v=0;v<p;++v)if(u!=v)
      I.cost[d][u][v]=(d+1)*(1+abs(v-u));
  }
  else if(family=="combo_forbidden"){
    I.arcs.assign(n,edges_complete(p));
    vector<int> ban(n,0);ban[0]=1;I.forbidden.push_back(ban);
    for(int d=0;d<n;++d)for(int u=0;u<p;++u)for(int v=0;v<p;++v)if(u!=v)
      I.cost[d][u][v]=1+d+(u<v?1:0);
  }
  else if(family=="combo_all"){
    I.arcs.assign(n,edges_complete(p));
    for(int d=0;d<n;++d)if(d%2==1)I.arcs[d]=edges_linear(p);
    if(n>=3)I.eligible[n-1]={0,p-1};
    for(int r=1;r<p-1;++r)I.heights[r]=max(1,n-1);
    for(int d=0;d<n;++d)for(int u=0;u<p;++u)for(int v=0;v<p;++v)if(u!=v)
      I.cost[d][u][v]=(d+1)*(1+abs(u-v));
    vector<int> ban(n,0);ban[0]=1;I.forbidden.push_back(ban);
  }
  else if(family=="unreachable"){
    I.arcs[n-1].clear();
  }
  else require(family=="classic","unknown instance family: "+family);
  validate_input(I);return I;
}

// Constructive (not shortest-path oracle) perfect-to-perfect solution on 3/4 pegs.
static vector<Move> constructive(const Instance& I){
  if(!is_perfect(I.initial)||!is_perfect(I.final)||!I.goalPegs.empty()||!unrestricted_capacity(I)||!all_discs_same_graph(I)||I.p>4)return {};
  int a=I.initial[0],b=I.final[0];if(a==b)return {};
  vector<Move> moves;
  // 3-peg general recursive algorithm from Hinz et al., Algorithm 23.
  if(I.p==3){
    // Strongly connected is sufficient; recursion needs both arcs if (a,b) absent.
    function<bool(int,int,int)> rec=[&](int discCount,int u,int v)->bool{
      if(discCount==0||u==v)return true;
      int w=3-u-v, d=discCount-1;
      if(arc_exists(I,d,u,v)){
        if(!rec(discCount-1,u,w))return false;
        moves.push_back({d,u,v});
        return rec(discCount-1,w,v);
      }
      if(!arc_exists(I,d,u,w)||!arc_exists(I,d,w,v))return false;
      if(!rec(discCount-1,u,v))return false;
      moves.push_back({d,u,w});
      if(!rec(discCount-1,v,u))return false;
      moves.push_back({d,w,v});
      return rec(discCount-1,u,v);
    };
    if(!rec(I.n,a,b))return {};
  } else if(I.p==4&&complete_graph(I)){
    // Frame-Stewart construction; no claim of optimality is required for use as horizon.
    vector<vector<uint64_t>> F(5,vector<uint64_t>(I.n+1,0));
    for(int k=1;k<=I.n;++k){F[3][k]=2*F[3][k-1]+1;
      F[4][k]=F[3][k];
      for(int j=1;j<k;++j)F[4][k]=min(F[4][k],2*F[4][j]+F[3][k-j]);
    }
    function<void(int,int,int,int,vector<int>)> rec=[&](int first,int cnt,int u,int v,vector<int> pegs){
      if(cnt==0||u==v)return;
      if(cnt==1){moves.push_back({first,u,v});return;}
      if((int)pegs.size()==3){
        int spare=-1;for(int r:pegs)if(r!=u&&r!=v)spare=r;
        require(spare>=0,"missing auxiliary peg");
        rec(first,cnt-1,u,spare,pegs);moves.push_back({first+cnt-1,u,v});
        rec(first,cnt-1,spare,v,pegs);return;
      }
      int j=1;uint64_t z=UINT64_MAX;
      for(int k=1;k<cnt;++k){uint64_t val=2*F[4][k]+F[3][cnt-k];if(val<z){z=val;j=k;}}
      int storage=-1;for(int r:pegs)if(r!=u&&r!=v){storage=r;break;}
      rec(first,j,u,storage,pegs);
      vector<int> smaller;for(int r:pegs)if(r!=storage)smaller.push_back(r);
      rec(first+j,cnt-j,u,v,smaller);
      rec(first,j,storage,v,pegs);
    };
    rec(0,I.n,a,b,{0,1,2,3});
  } else return {};
  try{verify_path(I,moves, [&](){double v=0;for(auto m:moves)v+=I.cost[m.d][m.u][m.v];return v;}());}
  catch(const exception&){return {};}
  return moves;
}


// Projection data are generated without using a full-instance shortest-path oracle.
// Their graphs retain only selected discs and their individual admissibility,
// while dropping restrictions involving discarded discs, capacities, and forbidden states.
struct ProjectionCut {
  vector<int> discs; double minMoves=INF, minCost=INF;
  bool unreachable=false;
};
struct ProjectionSet {
  vector<ProjectionCut> cuts; int infeasibleProjections=0;
  double seconds=0;
};
static Instance reduced_instance(const Instance& I,const vector<int>& subset,bool unit){
  Instance R;R.name="projection";R.family=I.family;R.n=(int)subset.size();R.p=I.p;
  R.goalPegs=I.goalPegs;
  R.heights.assign(R.p,R.n);
  R.mass.assign(R.n,1.0);
  R.massCapacity.assign(R.p,(double)R.n);
  R.initial.resize(R.n);R.final.resize(R.n);R.arcs.resize(R.n);
  R.eligible.resize(R.n);
  R.cost.assign(R.n,vector<vector<double>>(R.p,vector<double>(R.p,1.0)));
  for(int k=0;k<R.n;++k){int d=subset[k];
    R.initial[k]=I.initial[d];R.final[k]=I.final[d];
    R.arcs[k]=I.arcs[d];R.eligible[k]=I.eligible[d];
    if(!unit)R.cost[k]=I.cost[d];
  }
  validate_input(R);return R;
}
static ProjectionSet generate_projections(const Instance& I,int maxK){
  auto clock=Clock::now();ProjectionSet P;
  if(maxK<2||I.n<3)return P;
  // Keep only PROPER subsets to avoid solving the original problem as preprocessing.
  int cap=min({maxK,I.n-1,4});
  require(I.n<=15,"projection bit mask supports at most 15 discs");
  for(unsigned mask=1;mask<(1u<<I.n);++mask){
    vector<int> S;for(int d=0;d<I.n;++d)if(mask&(1u<<d))S.push_back(d);
    if((int)S.size()<2||(int)S.size()>cap)continue;
    auto unit=dijkstra(reduced_instance(I,S,true),1000000);
    auto cost=all_unit_cost(I)?unit:dijkstra(reduced_instance(I,S,false),1000000);
    ProjectionCut c;c.discs=move(S);
    // All projected graphs are small for k<=4. Missing evaluation would be an error.
    require(unit.evaluated&&cost.evaluated,"small projection unexpectedly too large");
    c.unreachable=!(unit.reachable&&cost.reachable);
    if(c.unreachable)++P.infeasibleProjections;
    else{c.minMoves=unit.value;c.minCost=cost.value;}
    P.cuts.push_back(move(c));
  }
  P.seconds=secs(clock);return P;
}
static bool compare_projection_to_path(const Instance& I,const ProjectionSet& P,const Reference& ref){
  if(!ref.evaluated||!ref.reachable)return true;
  for(const auto& cut:P.cuts){if(cut.unreachable)return false;
    double count=0,cost=0;
    for(auto m:ref.path)if(find(cut.discs.begin(),cut.discs.end(),m.d)!=cut.discs.end()){
      ++count;cost+=I.cost[m.d][m.u][m.v];
    }
    if(count+EPS<cut.minMoves||cost+EPS<cut.minCost)return false;
  }
  return true;
}

struct HorizonChoice {int H=0;string source;};
static HorizonChoice choose_horizon(const Instance& I,const Reference& ref,int slack,const string& policy){
  if(policy=="legacy"){
    auto construct=constructive(I);
    if(all_unit_cost(I)&&!construct.empty())return {(int)construct.size()+slack,"constructive"};
    if(all_unit_cost(I)&&ref.evaluated&&ref.reachable)return {ref.steps+slack,"reference_derived"};
    uint64_t maxH=integer_power(I.p,I.n)-1;
    require(maxH+(uint64_t)slack<=INT32_MAX,"horizon beyond integer range");
    return {(int)maxH+slack,"universal"};
  }
  // CRITICAL: The independent policy NEVER uses Dijkstra distances or move counts.
  require(policy=="independent","invalid horizon policy");
  uint64_t upper=integer_power(I.p,I.n)-1;
  string source="universal";
  auto construct=constructive(I);
  if(!construct.empty()){
    if(all_unit_cost(I)){
      upper=min(upper,(uint64_t)construct.size());
      source="constructive";
    }else{
      double cmin=INF, costUB=0;
      for(int d=0;d<I.n;++d)for(auto [u,v]:I.arcs[d])
        cmin=min(cmin,I.cost[d][u][v]);
      for(auto m:construct) costUB+=I.cost[m.d][m.u][m.v];
      // All move costs strictly positive: an optimal solution with K moves
      // costs at least K*cmin. Its objective is <= costUB. Hence
      // K <= floor(costUB/cmin). If some costs are zero, use p^n-1.
      if(cmin>0 && cmin<INF){
        auto candidate=(uint64_t)floor(costUB/cmin+1e-8);
        upper=min(upper,candidate);
        source="constructive_cost_bound";
      }
    }
  }
  require(upper+(uint64_t)slack<=INT32_MAX,"horizon beyond integer range");
  return {(int)upper+slack,source};
}

struct RunResult {
  string status="NOT_RUN",verified="NA",message="";
  double runtime=0,buildSeconds=0,totalSeconds=0,obj=INF,bound=INF,gap=INF;
  double lpBound=INF,lpSeconds=0,projectionSeconds=0;
  string lpStatus="NOT_RUN"; int projectionRows=0,projectionSubsets=0;
  int variables=0,binaries=0,rows=0,fixedx=0,fixedy=0,steps=-1,solutionCount=0;
  double nodes=0;
};
static string tier_name(int k){static const vector<string> names={"base","preprocess","incidence","full","full_projection"};return names.at(k);}

#ifndef HANOI_NO_GUROBI
struct Gurobi {
  GRBenv* env=nullptr;GRBmodel* model=nullptr;int variables=0,rows=0;
  explicit Gurobi(double sec,bool verbose,int seed){
    int rc=GRBloadenv(&env,nullptr);if(rc)throw runtime_error("GRBloadenv failed: "+to_string(rc));
    if((rc=GRBsetintparam(env,"OutputFlag",verbose?1:0)))fail(rc);
    if((rc=GRBsetdblparam(env,"TimeLimit",sec)))fail(rc);
    if((rc=GRBsetintparam(env,"Threads",1)))fail(rc);
    if((rc=GRBsetintparam(env,"Seed",seed)))fail(rc);
    if((rc=GRBsetdblparam(env,"MIPGap",1e-8)))fail(rc);
    if((rc=GRBnewmodel(env,&model,"hanoi_mip",0,nullptr,nullptr,nullptr,nullptr,nullptr)))fail(rc);
  }
  ~Gurobi(){if(model)GRBfreemodel(model);if(env)GRBfreeenv(env);}
  Gurobi(const Gurobi&)=delete;Gurobi& operator=(const Gurobi&)=delete;
  [[noreturn]]void fail(int rc) const{throw runtime_error("Gurobi error "+to_string(rc)+": "+(env?string(GRBgeterrormsg(env)):"no environment"));}
  int var(double obj,double lo,double hi,char type){int index=variables++;
    int rc=GRBaddvar(model,0,nullptr,nullptr,obj,lo,hi,type,nullptr);if(rc)fail(rc);return index;}
  void row(vector<pair<int,double>> a,char sense,double rhs){
    sort(a.begin(),a.end());vector<int> ind;vector<double> val;
    for(auto[j,c]:a){if(!val.empty()&&ind.back()==j)val.back()+=c;else{ind.push_back(j);val.push_back(c);}}
    vector<int> nzInd;vector<double> nzVal;for(size_t k=0;k<ind.size();++k)if(fabs(val[k])>1e-13){nzInd.push_back(ind[k]);nzVal.push_back(val[k]);}
    int rc=GRBaddconstr(model,(int)nzInd.size(),nzInd.data(),nzVal.data(),sense,rhs,nullptr);
    if(rc)fail(rc);
    ++rows;
  }
};
static RunResult run_mip(const Instance& I,int H,int tier,double time,bool verbose,
                         int seed,const ProjectionSet& PC,double lpTime){
  auto start=Clock::now();RunResult out;
  require(H>=0,"negative horizon");
  if(H==0){
    RunResult zero;zero.status=is_goal(I,I.initial)&&valid_state(I,I.initial)?"OPTIMAL":"INFEASIBLE";
    if(zero.status=="OPTIMAL"){zero.obj=zero.bound=zero.gap=0;zero.steps=0;zero.verified="PASS";}
    return zero;
  }
  if(!valid_state(I,I.initial)||(I.goalPegs.empty()&&!valid_state(I,I.final))){
    RunResult r;r.status="INFEASIBLE";return r;
  }
  Gurobi M(time,verbose,seed);
  const int n=I.n,p=I.p;
  const int posCount=n*p*(H+1);
  vector<int> x(posCount,-1);
  auto xid=[&](int d,int r,int t)->int{return x[(d*p+r)*(H+1)+t];};
  vector<Move> movements;
  for(int d=0;d<n;++d)for(auto[u,v]:I.arcs[d])movements.push_back({d,u,v});
  int k=(int)movements.size();vector<int> y((size_t)k*H,-1);
  auto yid=[&](int a,int t)->int{return y[(size_t)a*H+(t-1)];};
  vector<vector<int>> in(n*p),outarcs(n*p);
  for(int a=0;a<k;++a){auto m=movements[a];outarcs[m.d*p+m.u].push_back(a);in[m.d*p+m.v].push_back(a);}
  vector<vector<int>> from(n,vector<int>(p,999999)),to(n,vector<int>(p,999999));
  // Reachability in individual movement graphs. Other discs/capacities ignored.
  if(tier>=1){
    for(int d=0;d<n;++d){
      auto distances=[&](int origin,bool reverse)->vector<int>{
        vector<int> dist(p,999999);queue<int> q;dist[origin]=0;q.push(origin);
        while(!q.empty()){int u=q.front();q.pop();for(auto[a,b]:I.arcs[d]){
          int dest=reverse?a:b, src=reverse?b:a;
          if(src==u&&dist[dest]>dist[u]+1){dist[dest]=dist[u]+1;q.push(dest);}
        }}return dist;
      };
      from[d]=distances(I.initial[d],false);
      if(I.goalPegs.empty())to[d]=distances(I.final[d],true);
      else for(int r=0;r<p;++r){int dd=999999;for(int goal:I.goalPegs)dd=min(dd,distances(goal,true)[r]);to[d][r]=dd;}
    }
  }
  for(int d=0;d<n;++d)for(int r=0;r<p;++r)for(int t=0;t<=H;++t){
    double lo=0,hi=1;
    if(t==0){lo=hi=(I.initial[d]==r?1:0);}
    if(t==H&&I.goalPegs.empty()){lo=hi=(I.final[d]==r?1:0);}
    if(find(I.eligible[d].begin(),I.eligible[d].end(),r)==I.eligible[d].end() && lo<0.5){lo=hi=0;++out.fixedx;}
    if(tier>=1&&(from[d][r]>t||to[d][r]>H-t)&&lo<0.5){lo=hi=0;++out.fixedx;}
    x[(d*p+r)*(H+1)+t]=M.var(0,lo,hi,GRB_CONTINUOUS);
  }
  for(int a=0;a<k;++a){auto m=movements[a];
    for(int t=1;t<=H;++t){double ub=1;
      if(tier>=1&&(from[m.d][m.u]>t-1||to[m.d][m.v]>H-t)){ub=0;++out.fixedy;}
      y[(size_t)a*H+t-1]=M.var(I.cost[m.d][m.u][m.v],0,ub,GRB_BINARY);
    }
  }
  vector<int> w(p,-1);
  if(!I.goalPegs.empty())for(int r:I.goalPegs)w[r]=M.var(0,0,1,GRB_CONTINUOUS);
  // Register variables before adding matrix rows (Gurobi uses lazy updates).
  {int rc=GRBupdatemodel(M.model);if(rc)M.fail(rc);}
  // Initial/terminal states already fixed through bounds, or goal-selection rows below.
  for(int d=0;d<n;++d)for(int r=0;r<p;++r){
    for(int t=1;t<=H;++t){
      vector<pair<int,double>> bal={{xid(d,r,t),1},{xid(d,r,t-1),-1}};
      for(int a:in[d*p+r])bal.push_back({yid(a,t),-1});
      for(int a:outarcs[d*p+r])bal.push_back({yid(a,t),1});
      M.row(move(bal),GRB_EQUAL,0);
      vector<pair<int,double>> dep={{xid(d,r,t-1),-1}};
      for(int a:outarcs[d*p+r])dep.push_back({yid(a,t),1});
      M.row(move(dep),GRB_LESS_EQUAL,0);
    }
  }
  if(!I.goalPegs.empty()){
    vector<pair<int,double>> choice;
    for(int r:I.goalPegs)choice.push_back({w[r],1});
    M.row(move(choice),GRB_EQUAL,1);
    for(int d=0;d<n;++d)for(int r=0;r<p;++r){
      vector<pair<int,double>> eq={{xid(d,r,H),1}};if(w[r]>=0)eq.push_back({w[r],-1});
      M.row(move(eq),GRB_EQUAL,0);
    }
  }
  set<pair<int,int>> unordered;
  for(auto m:movements)unordered.insert(minmax(m.u,m.v));
  for(int t=1;t<=H;++t){
    vector<pair<int,double>> single;
    for(int a=0;a<k;++a)single.push_back({yid(a,t),1});
    M.row(move(single),GRB_LESS_EQUAL,1);
    for(int b=0;b<n-1;++b)for(auto[u,v]:unordered){
      vector<pair<int,double>> st={{xid(b,u,t-1),1},{xid(b,v,t-1),1}};
      for(int a=0;a<k;++a){auto m=movements[a];if(m.d>b&&((m.u==u&&m.v==v)||(m.u==v&&m.v==u)))st.push_back({yid(a,t),1});}
      M.row(move(st),GRB_LESS_EQUAL,1);
    }
    if(tier>=1&&t<H){
      vector<pair<int,double>> noIdle;
      for(int a=0;a<k;++a){noIdle.push_back({yid(a,t+1),1});noIdle.push_back({yid(a,t),-1});}
      M.row(move(noIdle),GRB_LESS_EQUAL,0);
    }
    if(tier>=2)for(int b=0;b<n-1;++b)for(int r=0;r<p;++r){
      for(int side=0;side<2;++side){
        vector<pair<int,double>> inc={{xid(b,r,t-1+side),1}};
        for(int a=0;a<k;++a){auto m=movements[a];if(m.d>b&&(m.u==r||m.v==r))inc.push_back({yid(a,t),1});}
        M.row(move(inc),GRB_LESS_EQUAL,1);
      }
    }
    if(tier>=3&&p==3)for(int b=0;b<n;++b)for(int r=0;r<p;++r){
      for(int side=0;side<2;++side){
        vector<pair<int,double>> spare={{xid(b,r,t-1+side),-1}};
        for(int a=0;a<k;++a){auto m=movements[a];
          if((m.d==b&&(side==0?m.u==r:m.v==r))||(m.d>b&&m.u!=r&&m.v!=r))
            spare.push_back({yid(a,t),1});
        }
        M.row(move(spare),GRB_LESS_EQUAL,0);
      }
    }
  }
  // Peg height and mass capacity on every state, including endpoints.
  for(int r=0;r<p;++r)for(int t=0;t<=H;++t){
    vector<pair<int,double>> height,weight;
    for(int d=0;d<n;++d){height.push_back({xid(d,r,t),1});weight.push_back({xid(d,r,t),I.mass[d]});}
    M.row(move(height),GRB_LESS_EQUAL,I.heights[r]);
    M.row(move(weight),GRB_LESS_EQUAL,I.massCapacity[r]);
  }
  // Exclude individually listed regular states at ALL times, including the ends.
  for(const auto& state:I.forbidden)for(int t=0;t<=H;++t){
    vector<pair<int,double>> notState;
    for(int d=0;d<n;++d)notState.push_back({xid(d,state[d],t),1});
    M.row(move(notState),GRB_LESS_EQUAL,n-1);
  }
  if(tier==4){
    out.projectionSubsets=(int)PC.cuts.size();out.projectionSeconds=PC.seconds;
    for(const auto& cut:PC.cuts){
      if(cut.unreachable){M.row({},GRB_GREATER_EQUAL,1.0);++out.projectionRows;continue;}
      vector<pair<int,double>> mv,cv;
      for(int a=0;a<k;++a){auto m=movements[a];
        if(find(cut.discs.begin(),cut.discs.end(),m.d)==cut.discs.end())continue;
        for(int t=1;t<=H;++t){
          mv.push_back({yid(a,t),1});
          cv.push_back({yid(a,t),I.cost[m.d][m.u][m.v]});
        }
      }
      // These are static, globally valid inequalities, NOT Gurobi lazy constraints.
      M.row(move(mv),GRB_GREATER_EQUAL,cut.minMoves);++out.projectionRows;
      if(!all_unit_cost(I)){
        M.row(move(cv),GRB_GREATER_EQUAL,cut.minCost);++out.projectionRows;
      }
    }
  }
  out.variables=M.variables;out.binaries=k*H;out.rows=M.rows;
  // Continuous-relaxation optimum, computed in an independent COPY of the model.
  // This does not alter the subsequent MIP solve or consume its TimeLimit.
  {int rc=GRBupdatemodel(M.model);if(rc)M.fail(rc);}
  {
    auto lpClock=Clock::now();GRBmodel* LP=GRBcopymodel(M.model);
    if(!LP)throw runtime_error("GRBcopymodel failed");
    try{
      for(int a=0;a<k;++a)for(int t=1;t<=H;++t){
        int rc=GRBsetcharattrelement(LP,GRB_CHAR_ATTR_VTYPE,yid(a,t),GRB_CONTINUOUS);
        if(rc)M.fail(rc);
      }
      GRBenv* lep=GRBgetenv(LP);require(lep!=nullptr,"LP model environment missing");
      int rc=GRBsetdblparam(lep,"TimeLimit",lpTime);if(rc)M.fail(rc);
      rc=GRBsetintparam(lep,"OutputFlag",0);if(rc)M.fail(rc);
      rc=GRBupdatemodel(LP);if(rc)M.fail(rc);
      rc=GRBoptimize(LP);if(rc)M.fail(rc);
      int lpStatus=0;rc=GRBgetintattr(LP,GRB_INT_ATTR_STATUS,&lpStatus);if(rc)M.fail(rc);
      out.lpStatus=(lpStatus==GRB_OPTIMAL?"OPTIMAL":lpStatus==GRB_TIME_LIMIT?"TIME_LIMIT":lpStatus==GRB_INFEASIBLE?"INFEASIBLE":to_string(lpStatus));
      if(lpStatus==GRB_OPTIMAL){
        double obj=INF;rc=GRBgetdblattr(LP,GRB_DBL_ATTR_OBJVAL,&obj);if(rc)M.fail(rc);
        out.lpBound=obj;
      }
    }catch(...){GRBfreemodel(LP);throw;}
    GRBfreemodel(LP);out.lpSeconds=secs(lpClock);
  }
  out.buildSeconds=secs(start);
  int rc=GRBoptimize(M.model);if(rc)M.fail(rc);
  int status=0,count=0;
  if((rc=GRBgetintattr(M.model,GRB_INT_ATTR_STATUS,&status)))M.fail(rc);
  if((rc=GRBgetintattr(M.model,GRB_INT_ATTR_SOLCOUNT,&count)))M.fail(rc);
  out.solutionCount=count;
  // Record the dual bound even if no feasible incumbent was found.
  // Gurobi can provide a branch-and-bound lower bound in such cases.
  double dual=INF;
  if(GRBgetdblattr(M.model,GRB_DBL_ATTR_OBJBOUND,&dual)==0 && isfinite(dual) && fabs(dual)<1e90)
    out.bound=dual;
  double nodes=0;
  if(GRBgetdblattr(M.model,GRB_DBL_ATTR_NODECOUNT,&nodes)==0)out.nodes=nodes;
  out.status=to_string(status);
  switch(status){
    case GRB_OPTIMAL:out.status="OPTIMAL";break;
    case GRB_INFEASIBLE:out.status="INFEASIBLE";break;
    case GRB_TIME_LIMIT:out.status="TIME_LIMIT";break;
    case GRB_INF_OR_UNBD:out.status="INF_OR_UNBD";break;
    case GRB_UNBOUNDED:out.status="UNBOUNDED";break;
    default:out.status="OTHER_"+to_string(status);
  }
  double runtime=0;GRBgetdblattr(M.model,GRB_DBL_ATTR_RUNTIME,&runtime);out.runtime=runtime;
  if(count>0){
    if((rc=GRBgetdblattr(M.model,GRB_DBL_ATTR_OBJVAL,&out.obj)))M.fail(rc);
    GRBgetdblattr(M.model,GRB_DBL_ATTR_MIPGAP,&out.gap);
    vector<double> sol(M.variables,0);
    if((rc=GRBgetdblattrarray(M.model,GRB_DBL_ATTR_X,0,M.variables,sol.data())))M.fail(rc);
    vector<Move> extracted;
    for(int t=1;t<=H;++t)for(int a=0;a<k;++a)if(sol[yid(a,t)]>0.5)extracted.push_back(movements[a]);
    out.steps=(int)extracted.size();
    try{verify_path(I,extracted,out.obj);out.verified="PASS";}
    catch(const exception& e){out.verified="FAIL";out.message=e.what();}
  }
  if(out.runtime<=0)out.runtime=secs(start)-out.buildSeconds;
  out.totalSeconds=secs(start);
  return out;
}
#else
static RunResult run_mip(const Instance&,int,int,double,bool,int,const ProjectionSet&,double){RunResult r;r.status="NO_GUROBI";return r;}
#endif

static vector<Instance> cases_for(string mode){
  vector<Instance> C;
  auto add=[&](string fam,int n,int p=3){C.push_back(make_instance(fam,n,p));};
  if(mode=="smoke"){
    add("classic",3);add("weighted",3);add("hybrid",3);
    add("combo_weighted_cyclic",3);add("combo_hybrid_capacity",3);
    add("combo_weighted_eligibility",3,4);
    add("combo_forbidden",3);add("combo_all",3);
  }else if(mode=="pilot"||mode=="study"){
    add("classic",5);add("classic",4,4);add("linear",4);add("cyclic",4);
    add("weighted",4);add("hybrid",4);add("capacity",4);
    add("combo_weighted_cyclic",3);add("combo_hybrid_capacity",4);
    add("combo_weighted_eligibility",3,4);
    add("combo_forbidden",3);add("combo_all",3);
    if(mode=="study"){
      add("classic",6);add("weighted",5);add("combo_weighted_cyclic",4);
      add("combo_hybrid_capacity",3);add("combo_weighted_eligibility",4,4);
    }
  }else require(false,"mode must be smoke, pilot or study");
  return C;
}
static Params parse(int argc,char** argv){
  Params P;
  for(int a=1;a<argc;++a){string s=argv[a];auto value=[&]()->string{require(a+1<argc,"missing value for "+s);return argv[++a];};
    if(s=="--mode")P.mode=value();
    else if(s=="--out")P.outfile=value();
    else if(s=="--time")P.timelimit=stod(value());
    else if(s=="--horizon")P.horizonPolicy=value();
    else if(s=="--slack")P.slack=stoi(value());
    else if(s=="--projection-max")P.projectionMax=stoi(value());
    else if(s=="--lp-time")P.lpTimeLimit=stod(value());
    else if(s=="--seeds"){P.seeds.clear();string ss=value();stringstream in(ss);string item;
      while(getline(in,item,',')){require(!item.empty(),"empty solver seed");P.seeds.push_back(stoi(item));}}
    else if(s=="--variants")P.onlyVariants=value();
    else if(s=="--case")P.caseFilter=value();
    else if(s=="--verbose")P.verbose=true;
    else if(s=="--help"){
      cout<<"Usage: hanoi_benchmark --mode smoke|pilot|study --horizon independent --out results.csv --time 120 --lp-time 30 --seeds 1,2,3 --projection-max 3 --slack 0 --variants trio|full|full_projection|base|all --case substring [--verbose]\n";
      exit(0);
    }else throw runtime_error("unknown option: "+s);
  }
  require(P.timelimit>0&&P.lpTimeLimit>0&&P.slack>=0,"positive time limits and nonnegative slack required");
  require(P.projectionMax>=2&&P.projectionMax<=4,"projection-max must be 2,3 or 4");
  require(!P.seeds.empty(),"at least one seed required");
  for(int seed:P.seeds)require(seed>=0&&seed<2000000000,"invalid seed");
  require(P.onlyVariants=="all"||P.onlyVariants=="trio"||P.onlyVariants=="base"||P.onlyVariants=="preprocess"||P.onlyVariants=="incidence"||P.onlyVariants=="full"||P.onlyVariants=="full_projection","bad --variants");
  require(P.horizonPolicy=="independent"||P.horizonPolicy=="legacy","bad --horizon policy");
  return P;
}
static string compare_to_reference(const Reference& ref,const RunResult& r){
  if(!ref.evaluated)return "NOT_CHECKED";
  if(r.status=="NO_GUROBI")return "NOT_CHECKED";
  if(!ref.reachable){if(r.status=="INFEASIBLE")return "PASS";if(isfinite(r.obj))return "FAIL";return "UNDECIDED";}
  if(isfinite(r.obj)&&r.verified=="PASS"){
    if(r.obj+1e-5<ref.value)return "FAIL";
    if(r.status=="OPTIMAL")return fabs(r.obj-ref.value)<=1e-5*(1+ref.value)?"PASS":"FAIL";
    return "FEASIBLE";
  }
  if(r.status=="INFEASIBLE")return "FAIL";
  return "UNDECIDED";
}
int main(int argc,char** argv){
  try{
    Params P=parse(argc,argv);
    filesystem::path outpath(P.outfile);
    if(outpath.has_parent_path())filesystem::create_directories(outpath.parent_path());
    ofstream csv(P.outfile);require(csv.is_open(),"cannot write "+P.outfile);
    csv<<"instance,family,pegs,discs,formulation,seed,horizon,horizon_source,slack,reference_reachable,reference_cost,reference_moves,reference_seconds,visited_states,status,objective,best_bound,mip_gap,seconds,build_seconds,total_seconds,variables,binaries,rows,fixed_x,fixed_y,extracted_moves,path_verification,reference_check,message,horizon_policy,solution_count,bb_nodes,lp_bound,lp_seconds,lp_status,projection_generation_seconds,projection_subsets,projection_rows,projection_check,projection_max\n";
    auto instances=cases_for(P.mode);
    int passed=0,failed=0;
    for(const Instance& I:instances){
      if(!P.caseFilter.empty()&&I.name.find(P.caseFilter)==string::npos)continue;
      Reference ref=dijkstra(I);
      ProjectionSet PC=generate_projections(I,P.projectionMax);
      bool projectionPass=compare_projection_to_path(I,PC,ref);
      require(projectionPass,"FAILED projection correctness audit on "+I.name);
      HorizonChoice H=choose_horizon(I,ref,P.slack,P.horizonPolicy);
      cout<<I.name<<" ref="<<(ref.reachable?fmt(ref.value):(ref.evaluated?"UNREACHABLE":"not evaluated"))
          <<" H="<<H.H<<" ("<<H.source<<") projection_subsets="<<PC.cuts.size()<<"\n";
      for(int seed:P.seeds)for(int tier=0;tier<5;++tier){
        if(P.onlyVariants=="trio"&&tier!=0&&tier!=3&&tier!=4)continue;
        if(P.onlyVariants!="all"&&P.onlyVariants!="trio"&&P.onlyVariants!=tier_name(tier))continue;
        // For p>3, tier 3 is the incidence-strengthened model (no spare-peg cuts).
        RunResult R;
        try{R=run_mip(I,H.H,tier,P.timelimit,P.verbose,seed,PC,P.lpTimeLimit);}
        catch(const exception& e){R.status="ERROR";R.message=e.what();}
        string check=compare_to_reference(ref,R);
        if(check=="PASS")++passed;
        else if(check=="FAIL"||R.verified=="FAIL"||R.status=="ERROR")++failed;
        csv<<quote(I.name)<<","<<quote(I.family)<<","<<I.p<<","<<I.n<<","<<quote(tier_name(tier))<<","<<seed<<","<<H.H<<","<<quote(H.source)<<","<<P.slack<<","
           <<(ref.evaluated?(ref.reachable?"1":"0"):"")<<","<<(ref.reachable?fmt(ref.value):"")<<","<<(ref.reachable?to_string(ref.steps):"")<<","<<fmt(ref.elapsed)<<","<<ref.visited<<","<<quote(R.status)<<","<<fmt(R.obj)<<","<<fmt(R.bound)<<","<<fmt(R.gap)<<","<<fmt(R.runtime)<<","<<fmt(R.buildSeconds)<<","<<fmt(R.totalSeconds)<<","<<R.variables<<","<<R.binaries<<","<<R.rows<<","<<R.fixedx<<","<<R.fixedy<<","<<(R.steps>=0?to_string(R.steps):"")<<","<<quote(R.verified)<<","<<quote(check)<<","<<quote(R.message)<<","<<quote(P.horizonPolicy)<<","<<R.solutionCount<<","<<fmt(R.nodes)<<","<<fmt(R.lpBound)<<","<<fmt(R.lpSeconds)<<","<<quote(R.lpStatus)<<","<<fmt(PC.seconds)<<","<<PC.cuts.size()<<","<<R.projectionRows<<","<<(projectionPass?"PASS":"FAIL")<<","<<P.projectionMax<<"\n";
        csv.flush();
        cout<<"  seed="<<seed<<" "<<tier_name(tier)<<" "<<R.status<<" obj="<<fmt(R.obj)
            <<" LP="<<fmt(R.lpBound)<<" mipsec="<<fixed<<setprecision(3)<<R.runtime<<" check="<<check<<"\n";
      }
    }
    cout<<"Wrote "<<P.outfile<<". MIP checks: passed="<<passed<<" failed="<<failed<<"\n";
    return failed?2:0;
  }catch(const exception& e){cerr<<"ERROR: "<<e.what()<<"\n";return 1;}
}