//Mikaela Tereshkov
//Simulating Chronic-Stress-Induced Dendritic Pruning of CA3 Pyramidal Neurons in the Hippocampus With Tree Algorithms
//02/05/2026

#include <bits/stdc++.h>
using namespace std;

mt19937 rng(chrono::high_resolution_clock::now().time_since_epoch().count());
#define rnd(A, B)uniform_int_distribution<int>(A, B)(rng)

struct ch {
    static uint64_t splitmix64(uint64_t x) {
        x += 0x9e3779b97f4a7c15;
        x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9;
        x = (x ^ (x >> 27)) * 0x94d049bb133111eb;
        return x ^ (x >> 31);
    }

    size_t operator()(uint64_t x) const {
        static const uint64_t FIXED_RANDOM = chrono::steady_clock::now().time_since_epoch().count();
        return splitmix64(x + FIXED_RANDOM);
    }
};

struct node{
    int type, dep, id;
    double x,y,z,rad,dist;
    bool del=0;
    bool operator<(const node& other) const {
		if(dep!=other.dep)return dep<other.dep;
		else return dist>other.dist;
	}
};

struct stn{
    int n=0,s=100000000;
    double a=0.0;
};

class stree {
  private:
	const stn def = {0,100000000,0.0};
	vector<stn> segtree;
    int n;
  public:
	stree(int n) : n(n), segtree(n*2, def) {}
	void set(int ind, stn val) {
		ind+=n;
        segtree[ind].n+=val.n;
        segtree[ind].s=min(segtree[ind].s, val.s);
        segtree[ind].a+=val.a;
		for (; ind>1; ind/=2) {
            segtree[ind/2].n=max(segtree[ind].n, segtree[ind ^ 1].n);
            segtree[ind/2].s=min(segtree[ind].s, segtree[ind ^ 1].s);
            segtree[ind/2].a=segtree[ind].a+segtree[ind^1].a;
		}
	}
	stn query(int l, int r) {
		stn res=def;
		for (l+=n, r+=n; l<r; l/=2, r/=2) {
            res=segtree[l++];
            stn a=segtree[--r];
            res.n=max(res.n, a.n);
            res.s=min(res.s, a.s);
            res.a+=a.a;
		}
		return res;
	}
};

unordered_map<int, node, ch> info;
vector<vector<int>> adj;
vector<bool> seen;

#define sqr(A) ((A)*(A))

void dfs(int a, int nd, double rd){
    info[a].dist=rd;
    info[a].dep=nd;
    for(int i=0; i<adj[a].size(); i++){
        if(seen[adj[a][i]])continue;
        seen[adj[a][i]]=1;
        dfs(adj[a][i], nd+1, rd+sqrt(sqr(info[adj[a][i]].x-info[a].x)+sqr(info[adj[a][i]].y-info[a].y)+sqr(info[adj[a][i]].z-info[a].z)));
    }
}

int main(){
    cout<<"\033[36;1mWelcome!\033[37;22m\n\n";
    cout<<"Size?\n";
    int n; cin>>n;
    adj.resize(n+1);
    seen=vector<bool>(n+1,0);
    ifstream fin("PATH HERE");
    for(int i=1; fin>>info[i].id>>info[i].type>>info[i].x>>info[i].y>>info[i].z>>info[i].rad; i++){
        int a; fin>>a; 
        if(a!=-1)adj[a].push_back(i);
    }
    seen[1]=true;
    dfs(1, 0, 0);
    while(true){
        cout<<"\n0: Continue Simulation\n1: Get node info\n\n";
        int a; cin>>a;
        if(a){
            cout<<"\nNode id: ";
            int b; cin>>b;
            if(b>n||b<1){cout<<"Node out of bounds\n"; continue;}
            cout<<"Type: ";
            if(info[b].type==1)cout<<"soma";
            else if(info[b].type==3)cout<<"basal";
            else if(info[b].type==4)cout<<"apical";
            cout<<"\nX: "<<info[b].x<<"\nY: "<<info[b].y<<"\nZ: "<<info[b].z<<"\nRadius: "<<info[b].rad<<"\nDepth from soma: "<<info[b].dep<<"\nDistance from soma: "<<info[b].dist<<'\n';
            cout<<"Deleted: "<<((info[b].del) ? "yes" : "no");
            cout<<'\n';
        }else break;
    }
    priority_queue<int> pq;
    for(auto it=info.begin(); it!=info.end(); it++){
        pq.push(it->second.id);
    }
    int pruned=0;
    cout<<"Enter pool size: ";
    int m; cin>>m;
    set<pair<int,int>> cur;
    double ms;
    cout<<"Enter minimum remaining (usually 60.0-80.0): ";
    cin>>ms;
    cout<<"Enter retractions per day (usually 2-6, MUST be <pool size): ";
    int rpd; cin>>rpd;
    cout<<"Room for error on retractions: ";
    int rfe; cin>>rfe;
    cout<<"\n\033[36;1mStart of simulation\n\n";
    vector<int> pnodes;
    vector<bool> f(4, true);
    stree t(100000); int day;
    for(day=0; day<100000; day++){
        while(!pq.empty()&&cur.size()<m){
            int a=pq.top();
            long long wt=1;
            wt*=2;
            wt*=(n-info[a].dep);
            wt/=50;
            if(wt==0)wt++;
            wt+=(info[a].dist);
            wt/=50;
            if(wt==0)wt++;
            if(info[a].type==1)wt=0;
            cur.insert({wt, a});
            pq.pop();
        }
        int rd=rpd+rnd(-rfe, rfe);
        rd=max(rd, 0);
        for(int i=0; i<min(rd, int(cur.size())); i++){
            vector<pair<int,int>> pref;
            for(auto it=cur.begin(); it!=cur.end(); it++){
                pref.push_back(*it);
            }
            for(int i=0; i<pref.size()-1; i++){
                pref[i+1].first+=pref[i].first;
            }
            int a=rnd(0, pref.back().first);
            auto pnd=lower_bound(pref.begin(), pref.end(), make_pair(a,0));
            pnodes.push_back(pnd->second);
            for(auto it=cur.begin(); it!=cur.end(); it++){
                if(it->second==pnd->second){
                    cur.erase(it); break;
                }
            }
            pruned++;
            info[pnd->second].del=true;
            t.set(day, {1, info[pnd->second].dep, info[pnd->second].rad});

        }
        double ppc=double(pruned)/double(n);
        ppc*=100;
        if(ppc>=10&&f[0]){cout<<"\033[34;22mMild effects. Impaired memory and increased anxiety on day "<<day<<".\n"; f[0]=false;}
        if(ppc>=20&&f[1]){cout<<"\033[32;22mImpaired learning. Noticable deficits on day "<<day<<".\n"; f[1]=false;}
        if(ppc>=30&&f[2]){cout<<"\033[33;22mSignificant effects. Depression likely on day "<<day<<".\n"; f[2]=false;}
        if(ppc>=40&&f[3]){cout<<"\033[31;22mUnnatural levels of retraction on day "<<day<<".\n"; f[3]=false;}
        if(ppc>=90){cout<<"\033[31;22mGuaranteed death on day "<<day<<".\n"; break;}
        if(ppc>=max(100.0-ms, 0.0))break;
    }
    cout<<"\n\033[36;1mSimulation completed on day "<<day<<'\n';
    cout<<"\033[37;22m";
    while(true){
        cout<<"\n0: Get node info\n1. Range query\n2: Deleted nodes list\n3: Exit\n\n";
        int a; cin>>a;
        if(!a){
            cout<<"\nNode id: ";
            int b; cin>>b;
            if(b>n||b<1){cout<<"Node out of bounds\n"; continue;}
            cout<<"Type: ";
            if(info[b].type==1)cout<<"soma";
            else if(info[b].type==3)cout<<"basal";
            else if(info[b].type==4)cout<<"apical";
            cout<<"\nX: "<<info[b].x<<"\nY: "<<info[b].y<<"\nZ: "<<info[b].z<<"\nRadius: "<<info[b].rad<<"\nDepth from soma: "<<info[b].dep<<"\nDistance from soma: "<<info[b].dist<<'\n';
            cout<<"Deleted: "<<((info[b].del) ? "yes" : "no");
            cout<<'\n';
        }else if(a==1){
            cout<<"Starting day: ";
            int l,r; cin>>l;
            cout<<"Ending day: ";
            cin>>r;
            stn b=t.query(l,r);
            while(1){
                cout<<"\n   0: Total radius removed\n   1: Shallowest node pruned\n   2: Max nodes pruned in one day\n   3: Exit\n\n";
                int c; cin>>c;
                if(c==0)cout<<"Total radius: "<<b.a<<'\n';
                else if(c==1)cout<<"Shallowest node depth: "<<b.s<<'\n';
                else if(c==2)cout<<"Max nodes pruned in a day: "<<b.n<<'\n';
                else break; 
            }
        }else if(a==2){
            for(int i=0; i<pnodes.size()-1; i++)cout<<pnodes[i]<<", ";
            cout<<pnodes.back()<<'\n';
        }else break;
    }
    return 0;
}