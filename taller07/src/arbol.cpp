#include "arbol.hpp"
#include <cstdlib>
#include <cstring>
#include <cfloat>
#include <cmath>
#include <algorithm>
#include <vector>
#include <queue>

// ── Internos ──────────────────────────────────────────────────────────────────

static Nodo* nuevo_nodo(const char* id, Fuente f,
                        double lat, double lon, double alt,
                        const char* titulo, long ts, int dim) {
    Nodo* n = (Nodo*)malloc(sizeof(Nodo));
    n->reporte.id      = strdup(id);
    n->reporte.fuente  = f;
    n->reporte.lat     = lat;
    n->reporte.lon     = lon;
    n->reporte.alt     = alt;
    n->reporte.titulo  = strdup(titulo);
    n->reporte.timestamp = ts;
    n->dim       = dim;
    n->eliminado = false;
    n->izq       = nullptr;
    n->der       = nullptr;
    return n;
}

static void liberar_nodo(Nodo* n) {
    if (!n) return;
    free(n->reporte.id);
    free(n->reporte.titulo);
    free(n);
}

static void destruir_recursivo(Nodo* n) {
    if (!n) return;
    destruir_recursivo(n->izq);
    destruir_recursivo(n->der);
    liberar_nodo(n);
}

// ── Inserción ────────────────────────────────────────────────────────────────

static Nodo* insertar_rec(Nodo* nodo, const char* id, Fuente f,
                          double lat, double lon, double alt,
                          const char* titulo, long ts, int profundidad) {
    if (!nodo) {
        int dim = profundidad % 3;
        return nuevo_nodo(id, f, lat, lon, alt, titulo, ts, dim);
    }
    int dim = nodo->dim;
    double val = (dim == 0) ? lat : (dim == 1 ? lon : alt);
    double nval = (dim == 0) ? nodo->reporte.lat :
                  (dim == 1 ? nodo->reporte.lon : nodo->reporte.alt);
    if (val < nval)
        nodo->izq = insertar_rec(nodo->izq, id, f, lat, lon, alt, titulo, ts, profundidad+1);
    else
        nodo->der = insertar_rec(nodo->der, id, f, lat, lon, alt, titulo, ts, profundidad+1);
    return nodo;
}

// ── Init / Destroy ────────────────────────────────────────────────────────────

void kdtree_init(KDTree* t) {
    t->raiz  = nullptr;
    t->total = 0;
}

void kdtree_destroy(KDTree* t) {
    destruir_recursivo(t->raiz);
    t->raiz  = nullptr;
    t->total = 0;
}

// ── Insertar ─────────────────────────────────────────────────────────────────

bool kdtree_insertar(KDTree* t,
                     const char* id, Fuente f,
                     double lat, double lon, double alt,
                     const char* titulo, long ts) {
    t->raiz = insertar_rec(t->raiz, id, f, lat, lon, alt, titulo, ts, 0);
    t->total++;
    return true;
}

// ── Eliminar (lazy) ───────────────────────────────────────────────────────────

static bool marcar_eliminado(Nodo* n, const char* id) {
    // iterative DFS to find node by id
    // We must search the whole tree since the id is not the key
    if (!n) return false;
    // use a stack-based traversal
    std::vector<Nodo*> pila;
    pila.push_back(n);
    while (!pila.empty()) {
        Nodo* cur = pila.back(); pila.pop_back();
        if (!cur) continue;
        if (strcmp(cur->reporte.id, id) == 0) {
            cur->eliminado = true;
            return true;
        }
        pila.push_back(cur->izq);
        pila.push_back(cur->der);
    }
    return false;
}

bool kdtree_eliminar(KDTree* t, const char* id) {
    return marcar_eliminado(t->raiz, id);
}

// ── Distancias helper ────────────────────────────────────────────────────────

static double dist_sq(const Reporte& r, double ql, double qo, double qa) {
    double a = r.lat-ql, b = r.lon-qo, c = r.alt-qa;
    return a*a + b*b + c*c;
}
static double dist_man(const Reporte& r, double ql, double qo, double qa) {
    return std::fabs(r.lat-ql) + std::fabs(r.lon-qo) + std::fabs(r.alt-qa);
}
static double dist_cheb(const Reporte& r, double ql, double qo, double qa) {
    return std::max({std::fabs(r.lat-ql), std::fabs(r.lon-qo), std::fabs(r.alt-qa)});
}

// ── Vecino más cercano ────────────────────────────────────────────────────────
// Iterative with explicit stack to avoid stack overflow on deep trees

struct Frame {
    Nodo* nodo;
    bool  visitado_izq;
};

Nodo* kdtree_vecino(KDTree* t,
                    double ql, double qo, double qa,
                    Fuente filtro, bool usaFiltro,
                    Metrica m) {
    if (!t->raiz) return nullptr;

    Nodo*  mejor      = nullptr;
    double mejor_dist = DBL_MAX;

    // stack of (nodo, ya_exploramos_lado_cercano)
    struct StackEntry { Nodo* n; bool second; };
    std::vector<StackEntry> stk;
    stk.push_back({t->raiz, false});

    while (!stk.empty()) {
        StackEntry& e = stk.back();
        Nodo* cur = e.n;

        if (!cur) { stk.pop_back(); continue; }

        if (!e.second) {
            // First visit: decide which child is closer
            e.second = true;

            // Evaluate this node
            if (!cur->eliminado && (!usaFiltro || cur->reporte.fuente == filtro)) {
                double d;
                if (m == EUCLIDIANA)  d = dist_sq(cur->reporte, ql, qo, qa);
                else if (m == MANHATTAN) d = dist_man(cur->reporte, ql, qo, qa);
                else                  d = dist_cheb(cur->reporte, ql, qo, qa);

                bool mejor_nodo = false;
                if (d < mejor_dist) mejor_nodo = true;
                else if (d == mejor_dist && mejor &&
                         cur->reporte.timestamp < mejor->reporte.timestamp)
                    mejor_nodo = true;
                if (mejor_nodo) { mejor = cur; mejor_dist = d; }
            }

            int dim = cur->dim;
            double qval = (dim==0)?ql:(dim==1?qo:qa);
            double nval = (dim==0)?cur->reporte.lat:(dim==1?cur->reporte.lon:cur->reporte.alt);
            double diff = qval - nval;

            Nodo* cercano = (diff < 0) ? cur->izq : cur->der;
            Nodo* lejano  = (diff < 0) ? cur->der : cur->izq;

            // Push lejano first (explored second), then cercano (explored next)
            stk.push_back({lejano,  false});
            stk.push_back({cercano, false});
        } else {
            // Already processed this node and pushed children
            stk.pop_back();
        }
    }

    // Second pass: proper backtracking with pruning
    // The approach above doesn't prune correctly. Use proper recursive-style iterative.
    // Reset and do it properly with a real backtracking stack.
    mejor      = nullptr;
    mejor_dist = DBL_MAX;

    struct NNFrame { Nodo* n; int state; Nodo* cercano; Nodo* lejano; };
    std::vector<NNFrame> nn_stk;
    nn_stk.reserve(128);
    if (t->raiz) nn_stk.push_back({t->raiz, 0, nullptr, nullptr});

    while (!nn_stk.empty()) {
        NNFrame& f = nn_stk.back();
        Nodo* cur = f.n;

        if (!cur) { nn_stk.pop_back(); continue; }

        if (f.state == 0) {
            f.state = 1;
            // Evaluate node
            if (!cur->eliminado && (!usaFiltro || cur->reporte.fuente == filtro)) {
                double d;
                if (m == EUCLIDIANA)  d = dist_sq(cur->reporte, ql, qo, qa);
                else if (m == MANHATTAN) d = dist_man(cur->reporte, ql, qo, qa);
                else                  d = dist_cheb(cur->reporte, ql, qo, qa);
                bool upd = (d < mejor_dist) ||
                           (d == mejor_dist && mejor &&
                            cur->reporte.timestamp < mejor->reporte.timestamp);
                if (upd) { mejor = cur; mejor_dist = d; }
            }
            int dim = cur->dim;
            double qval = (dim==0)?ql:(dim==1?qo:qa);
            double nval = (dim==0)?cur->reporte.lat:(dim==1?cur->reporte.lon:cur->reporte.alt);
            double diff = qval - nval;
            f.cercano = (diff < 0) ? cur->izq : cur->der;
            f.lejano  = (diff < 0) ? cur->der : cur->izq;
            if (f.cercano) nn_stk.push_back({f.cercano, 0, nullptr, nullptr});
        } else if (f.state == 1) {
            f.state = 2;
            // Pruning: check if we need to explore lejano
            int dim = cur->dim;
            double qval = (dim==0)?ql:(dim==1?qo:qa);
            double nval = (dim==0)?cur->reporte.lat:(dim==1?cur->reporte.lon:cur->reporte.alt);
            double diff = std::fabs(qval - nval);
            bool explore_lejano = false;
            if (m == EUCLIDIANA)  explore_lejano = (diff*diff < mejor_dist);
            else if (m == MANHATTAN) explore_lejano = (diff < mejor_dist);
            else                  explore_lejano = (diff < mejor_dist);
            if (explore_lejano && f.lejano)
                nn_stk.push_back({f.lejano, 0, nullptr, nullptr});
        } else {
            nn_stk.pop_back();
        }
    }

    return mejor;
}

//Rango 3D

struct RangoEntry { long ts_insert_order; const Reporte* r; int idx; };

// Rango de Pruning
static void rango_iterativo(Nodo* raiz,
                             double lat_min, double lat_max,
                             double lon_min, double lon_max,
                             double alt_min, double alt_max,
                             std::vector<const Reporte*>& out) {
    if (!raiz) return;
    std::vector<Nodo*> pila;
    pila.push_back(raiz);
    while (!pila.empty()) {
        Nodo* cur = pila.back(); pila.pop_back();
        if (!cur) continue;

        if (!cur->eliminado) {
            const Reporte& r = cur->reporte;
            if (r.lat >= lat_min && r.lat < lat_max &&
                r.lon >= lon_min && r.lon < lon_max &&
                r.alt >= alt_min && r.alt < alt_max) {
                out.push_back(&r);
            }
        }

        int dim = cur->dim;
        double nval = (dim==0)?cur->reporte.lat:(dim==1?cur->reporte.lon:cur->reporte.alt);
        double rmin  = (dim==0)?lat_min:(dim==1?lon_min:alt_min);
        double rmax  = (dim==0)?lat_max:(dim==1?lon_max:alt_max);

        
        if (cur->izq && rmin < nval)   pila.push_back(cur->izq);
        
        if (cur->der && rmax > nval)   pila.push_back(cur->der);
    }
}

void kdtree_rango(KDTree* t,
                  double lat_min, double lat_max,
                  double lon_min, double lon_max,
                  double alt_min, double alt_max,
                  std::vector<const Reporte*>& out) {
    rango_iterativo(t->raiz, lat_min, lat_max, lon_min, lon_max, alt_min, alt_max, out);
}

//K Cercanos 

void kdtree_k_cercanos(KDTree* t,
                       int k,
                       double ql, double qo, double qa,
                       std::vector<std::pair<double,const Reporte*>>& out) {
    if (!t->raiz || k <= 0) return;

    // max-heap
    using Entry = std::tuple<double, long, const Reporte*>;
    std::priority_queue<Entry> heap;

    struct NNFrame { Nodo* n; int state; Nodo* cercano; Nodo* lejano; };
    std::vector<NNFrame> stk;
    stk.reserve(128);
    stk.push_back({t->raiz, 0, nullptr, nullptr});

    while (!stk.empty()) {
        NNFrame& f = stk.back();
        Nodo* cur = f.n;
        if (!cur) { stk.pop_back(); continue; }

        if (f.state == 0) {
            f.state = 1;
            if (!cur->eliminado) {
                double d = dist_sq(cur->reporte, ql, qo, qa);
                if ((int)heap.size() < k) {
                    heap.push({d, cur->reporte.timestamp, &cur->reporte});
                } else {
                    auto& top = heap.top();
                    bool reemplazar = (d < std::get<0>(top)) ||
                                      (d == std::get<0>(top) && cur->reporte.timestamp < std::get<1>(top));
                    if (reemplazar) { heap.pop(); heap.push({d, cur->reporte.timestamp, &cur->reporte}); }
                }
            }
            int dim = cur->dim;
            double qval = (dim==0)?ql:(dim==1?qo:qa);
            double nval = (dim==0)?cur->reporte.lat:(dim==1?cur->reporte.lon:cur->reporte.alt);
            double diff = qval - nval;
            f.cercano = (diff < 0) ? cur->izq : cur->der;
            f.lejano  = (diff < 0) ? cur->der : cur->izq;
            if (f.cercano) stk.push_back({f.cercano, 0, nullptr, nullptr});
        } else if (f.state == 1) {
            f.state = 2;
            // Pruning
            int dim = cur->dim;
            double qval = (dim==0)?ql:(dim==1?qo:qa);
            double nval = (dim==0)?cur->reporte.lat:(dim==1?cur->reporte.lon:cur->reporte.alt);
            double diff = qval - nval;
            double plane_dist_sq = diff * diff;
            bool explore = ((int)heap.size() < k) ||
                           (plane_dist_sq <= std::get<0>(heap.top()));
            if (explore && f.lejano) stk.push_back({f.lejano, 0, nullptr, nullptr});
        } else {
            stk.pop_back();
        }
    }

    while (!heap.empty()) {
        auto [d, ts, r] = heap.top(); heap.pop();
        out.push_back({std::sqrt(d), r});
    }
    std::sort(out.begin(), out.end(), [](const auto& a, const auto& b){
        if (a.first != b.first) return a.first < b.first;
        return a.second->timestamp < b.second->timestamp;
    });
}

//Rebalancear

static void recolectar(Nodo* n, std::vector<Reporte>& rep) {
    if (!n) return;
    std::vector<Nodo*> pila;
    pila.push_back(n);
    while (!pila.empty()) {
        Nodo* cur = pila.back(); pila.pop_back();
        if (!cur) continue;
        if (!cur->eliminado) rep.push_back(cur->reporte);
        pila.push_back(cur->izq);
        pila.push_back(cur->der);
    }
}

static Nodo* construir_balanceado(std::vector<Reporte>& reps, int lo, int hi, int profundidad) {
    if (lo > hi) return nullptr;
    int dim = profundidad % 3;
    int mid = (lo + hi) / 2;
    std::nth_element(reps.begin()+lo, reps.begin()+mid, reps.begin()+hi+1,
                     [dim](const Reporte& a, const Reporte& b){
                         if (dim == 0) return a.lat < b.lat;
                         if (dim == 1) return a.lon < b.lon;
                         return a.alt < b.alt;
                     });
    const Reporte& r = reps[mid];
    Nodo* n = nuevo_nodo(r.id, r.fuente, r.lat, r.lon, r.alt, r.titulo, r.timestamp, dim);
    n->izq = construir_balanceado(reps, lo, mid-1, profundidad+1);
    n->der = construir_balanceado(reps, mid+1, hi, profundidad+1);
    return n;
}

void kdtree_rebalancear(KDTree* t) {
    std::vector<Reporte> reps;
    recolectar(t->raiz, reps);
    destruir_recursivo(t->raiz);
    t->raiz  = nullptr;
    t->total = (int)reps.size();
    if (!reps.empty())
        t->raiz = construir_balanceado(reps, 0, (int)reps.size()-1, 0);
}
