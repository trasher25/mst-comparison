#include <iostream>
#include <vector>
#include <algorithm>
#include <random>
#include <numeric>
#include <chrono>
#include <fstream>
using namespace std;

struct edge { int u = 0, v = 0, w = -1; };

void cggen(int n, vector<edge>& edges) {
	int e_cnt = edges.size();
	using ParamType = std::uniform_int_distribution<int>::param_type;
	mt19937 gen(52);
	uniform_int_distribution<int> distrib;
	int ver_to_add = 0;
	int cr_add = 1;
	int cn_add;
	int k = 0;
	vector<int> ran_p(n);
	int j;
	iota(ran_p.begin(), ran_p.end(), 0);
	for (int i = n - 1; i > 0; i--) {
		distrib.param(ParamType(0, i));
		j = distrib(gen);
		swap(ran_p[i], ran_p[j]);
	}
	while(cr_add!=n) {
		distrib.param(ParamType(1, n - cr_add));
		cn_add = distrib(gen);
		while (cn_add--) {
			edges[k++] = { ver_to_add, cr_add, ran_p[cr_add]+1 };
			ver_to_add = cr_add++;
		}
		distrib.param(ParamType(0, cr_add - 1));
		ver_to_add = distrib(gen);
	}
	int step = 1;
	while (cr_add <= e_cnt) {
		for (int i = 0; i < n; i++) {
			edges[k++] = { ran_p[i], ran_p[(i + step) % n], ran_p[i] + n * step };
			cr_add++;
			if (cr_add > e_cnt) break;
		}
		step++;
	}
}

struct dsu {
	vector<int> parent, sz;
	dsu(int n) {
		parent.resize(n);
		sz.resize(n, 1);
		for (int i = 0; i < n; i++) {
			parent[i] = i;
		}
	}
	int find(int x) {
		if (parent[x] != x)
			parent[x] = find(parent[x]);
		return parent[x];
	}
	bool unite(int a, int b) {
		a = find(a);
		b = find(b);
		if (a == b) return false;
		if (sz[b] > sz[a]) swap(a, b);
		parent[b] = a;
		sz[a] += sz[b];
		return true;
	}
};

pair<long long, int> kruskal(int n, vector<edge> edges, vector<edge>& mst) {
	sort(edges.begin(), edges.end(),
		[](const edge& a, const edge& b) {return a.w < b.w; });
	dsu dsu_l(n);
	long long gr_weight = 0;
	int taken = 0;
	for (const edge& e : edges) {
		if (dsu_l.unite(e.u, e.v)) {
			mst[taken++] = e;
			gr_weight += e.w;
			if (taken == n - 1) break;
		}
	}
	return { gr_weight, taken };
}
pair<long long, int> boruvka(int n, vector<edge> edges, vector<edge>& mst) {
	int n_next, h, i, j, k=0;
	dsu dsu_l(n);
	vector<edge> e_cur(n);
	edge e;
	long long gr_weight = 0;
	for (int e_cnt = edges.size(); e_cnt != 0; e_cnt = n_next) {
		for (h = 0, n_next = 0; h < e_cnt; h++) {
			e = edges[h];
			i = dsu_l.find(e.u), j = dsu_l.find(e.v);
			if (i == j) continue;
			if (e_cur[i].w == -1 || e.w < e_cur[i].w) e_cur[i] = e;
			if (e_cur[j].w == -1 || e.w < e_cur[j].w) e_cur[j] = e;
			edges[n_next++] = e;
		}
		for (int h = 0; h < n; h++) {
			if (e_cur[h].w> -1 && dsu_l.unite(e_cur[h].u, e_cur[h].v)) {
				mst[k++] = e_cur[h];
				gr_weight += e_cur[h].w;
			}
		}
		fill(e_cur.begin(), e_cur.end(), edge{});
	}
	return { gr_weight, k };
}

pair<double, double> search_time_test(int size, int satr) {
	static vector<edge> edges;
	static vector<edge> mst;
	edges.resize(size * satr);
	mst.resize(size - 1);
	cggen(size, edges);
	auto start_kruskal = chrono::steady_clock::now();
	kruskal(size, edges, mst);
	auto end_kruskal = chrono::steady_clock::now();
	double time_kruskal = chrono::duration_cast<chrono::microseconds>(end_kruskal - start_kruskal).count();
	auto start_boruvka = chrono::steady_clock::now();
	boruvka(size, edges, mst);
	auto end_boruvka = chrono::steady_clock::now();
	double time_boruvka = chrono::duration_cast<chrono::microseconds>(end_boruvka - start_boruvka).count();
	
	return { time_kruskal, time_boruvka };
}

void add_to_file(const vector<double>& res, int satr, int size, ofstream& file)
{
	file << satr << ";" << size << ";";
	for (size_t k = 0; k < res.size(); k++)
		file << int(res[k]) << ";";
	file << "\n";
}

int main(){
	const int TEST_RUNS = 100;
	vector<int> satrs{2, 10, 20, 100, 0};
	ofstream file_fast("search_time_MST.csv");
	vector<edge> edges;
	vector<edge> mst;
	pair<double, double> result;
	for (int size = 1000; size <= 10000; size += 1000) {
		file_fast << "saturation;vertex;edge;kruskal_time;boruvka_time\n";
		for (auto satr : satrs) {
			if (satr == 0) {
				if (size <= 5000)
					satr = size / 2.5;
				else continue;
			}			
			double avg_kruskal = 0, avg_boruvka = 0;
			for (int run = 0; run < TEST_RUNS; run++) {
				result = search_time_test(size, satr);
				avg_kruskal += result.first, avg_boruvka += result.second;
			}
			add_to_file({ static_cast<double>(size * satr),
				avg_kruskal / TEST_RUNS, avg_boruvka / TEST_RUNS },
				satr, size, file_fast);
		}
	}
}