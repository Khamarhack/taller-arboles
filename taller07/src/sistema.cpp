#include "sistema.hpp"
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <algorithm>
#include <vector>
#include <string>

//Helpers

static Fuente parse_fuente(const char* s) {
    if (strcmp(s, "BODOQUE")   == 0) return BODOQUE;
    if (strcmp(s, "TULIO")     == 0) return TULIO;
    if (strcmp(s, "PATANA")    == 0) return PATANA;
    if (strcmp(s, "CALCETÍN")  == 0) return CALCETÍN;
    // fallback
    return TULIO;
}

static const char* fuente_str(Fuente f) {
    switch(f) {
        case BODOQUE:   return "BODOQUE";
        case TULIO:     return "TULIO";
        case PATANA:    return "PATANA";
        case CALCETÍN:  return "CALCETÍN";
    }
    return "UNKNOWN";
}

//Init / Destroy
void sistema_init(Sistema* s) {
    kdtree_init(&s->arbol);
}

void sistema_destroy(Sistema* s) {
    kdtree_destroy(&s->arbol);
}

//Procesamiento de comandos

void sistema_procesar(Sistema* s, const char* linea) {
    char buf[4096];
    strncpy(buf, linea, sizeof(buf)-1);
    buf[sizeof(buf)-1] = '\0';

    int len = (int)strlen(buf);
    while (len > 0 && (buf[len-1] == '\n' || buf[len-1] == '\r')) buf[--len] = '\0';

    char* p = buf;

    char cmd[64];
    int i = 0;
    while (*p && *p != ' ' && i < 63) cmd[i++] = *p++;
    cmd[i] = '\0';
    if (*p == ' ') p++;

    //AGREGAR
    if (strcmp(cmd, "AGREGAR") == 0) {
        char id[256], fuente_s[64];
        double lat, lon, alt;
        long ts;

        char tmp[4096];
        strncpy(tmp, p, sizeof(tmp)-1);
        tmp[sizeof(tmp)-1] = '\0';

        char* tok = strtok(tmp, " ");
        if (!tok) return;
        strncpy(id, tok, 255);

        tok = strtok(nullptr, " ");
        if (!tok) return;
        strncpy(fuente_s, tok, 63);

        tok = strtok(nullptr, " ");
        if (!tok) return;
        lat = atof(tok);

        tok = strtok(nullptr, " ");
        if (!tok) return;
        lon = atof(tok);

        tok = strtok(nullptr, " ");
        if (!tok) return;
        alt = atof(tok);

        tok = strtok(nullptr, ""); 
        if (!tok) return;

        // ecnontrar ultimo espacio
        char resto[4096];
        strncpy(resto, tok, sizeof(resto)-1);
        resto[sizeof(resto)-1] = '\0';
        //para espacios
        char* r = resto;
        while (*r == ' ') r++;

        // encontrar ultimo token
        char* last_space = nullptr;
        for (char* c = r; *c; c++)
            if (*c == ' ') last_space = c;

        char titulo[1024];
        if (!last_space) {
            //solo una palabra
            titulo[0] = '\0';
            ts = atol(r);
        } else {
            *last_space = '\0';
            strncpy(titulo, r, sizeof(titulo)-1);
            titulo[sizeof(titulo)-1] = '\0';
            ts = atol(last_space+1);
        }

        Fuente f = parse_fuente(fuente_s);

        // Validaciones
        if (f == PATANA && (alt < 0 || alt > 50)) {
            printf("ERROR: altitud inválida para fuente PATANA\n");
            return;
        }
        if (f == CALCETÍN && (alt < 800 || alt > 900)) {
            printf("ERROR: altitud inválida para fuente CALCETÍN\n");
            return;
        }
        if (s->ids.count(id)) {
            printf("ERROR: id=%s ya existe\n", id);
            return;
        }

        s->ids[id] = true;
        s->insercion.push_back({std::string(id), ts});
        kdtree_insertar(&s->arbol, id, f, lat, lon, alt, titulo, ts);
        return;
    }

    //VECINO_CERCANO
    if (strcmp(cmd, "VECINO_CERCANO") == 0) {
        char tok1[64], tok2[64], tok3[64];
        char flag[64] = "";
        double ql, qo, qa;

        char tmp[1024];
        strncpy(tmp, p, sizeof(tmp)-1);
        tmp[sizeof(tmp)-1] = '\0';

        char* tok = strtok(tmp, " ");
        if (!tok) return;
        ql = atof(tok);
        tok = strtok(nullptr, " ");
        if (!tok) return;
        qo = atof(tok);
        tok = strtok(nullptr, " ");
        if (!tok) return;
        qa = atof(tok);
        tok = strtok(nullptr, " ");
        if (tok) strncpy(flag, tok, 63);

        Metrica m = EUCLIDIANA;
        bool usaFiltro = false;
        Fuente filtro = BODOQUE;

        if (strlen(flag) > 0) {
            if (strcmp(flag, "MANHATTAN") == 0) {
                m = MANHATTAN;
            } else if (strcmp(flag, "CHEBYSHEV") == 0) {
                m = CHEBYSHEV;
            } else {

                usaFiltro = true;
                filtro = parse_fuente(flag);
            }
        }

        Nodo* res = kdtree_vecino(&s->arbol, ql, qo, qa, filtro, usaFiltro, m);
        if (res) {
            printf("%s %s\n", res->reporte.id, res->reporte.titulo);
        }
        return;
    }

    //RANGO
    if (strcmp(cmd, "RANGO") == 0) {
        char tmp[1024];
        strncpy(tmp, p, sizeof(tmp)-1);
        tmp[sizeof(tmp)-1] = '\0';

        double lat_min, lat_max, lon_min, lon_max, alt_min, alt_max;
        char* tok = strtok(tmp, " ");
        if (!tok) return; lat_min = atof(tok);
        tok = strtok(nullptr, " ");
        if (!tok) return; lat_max = atof(tok);
        tok = strtok(nullptr, " ");
        if (!tok) return; lon_min = atof(tok);
        tok = strtok(nullptr, " ");
        if (!tok) return; lon_max = atof(tok);
        tok = strtok(nullptr, " ");
        if (!tok) return; alt_min = atof(tok);
        tok = strtok(nullptr, " ");
        if (!tok) return; alt_max = atof(tok);

        std::vector<const Reporte*> found;
        kdtree_rango(&s->arbol, lat_min, lat_max, lon_min, lon_max, alt_min, alt_max, found);

        std::unordered_map<std::string, int> orden;
        for (int i = 0; i < (int)s->insercion.size(); i++)
            orden[s->insercion[i].first] = i;

        std::sort(found.begin(), found.end(), [&](const Reporte* a, const Reporte* b){
            return orden[a->id] < orden[b->id];
        });

        for (const Reporte* r : found)
            printf("%s %s\n", r->id, r->titulo);
        return;
    }

    //K_CERCANOS
    if (strcmp(cmd, "K_CERCANOS") == 0) {
        char tmp[1024];
        strncpy(tmp, p, sizeof(tmp)-1);
        tmp[sizeof(tmp)-1] = '\0';

        int k;
        double ql, qo, qa;
        char* tok = strtok(tmp, " ");
        if (!tok) return; k = atoi(tok);
        tok = strtok(nullptr, " ");
        if (!tok) return; ql = atof(tok);
        tok = strtok(nullptr, " ");
        if (!tok) return; qo = atof(tok);
        tok = strtok(nullptr, " ");
        if (!tok) return; qa = atof(tok);

        std::vector<std::pair<double, const Reporte*>> res;
        kdtree_k_cercanos(&s->arbol, k, ql, qo, qa, res);

        for (auto& [d, r] : res) {
            printf("%s\t%s\t%.4f\n", r->id, r->titulo, d);
        }
        return;
    }

    //ELIMINAR
    if (strcmp(cmd, "ELIMINAR") == 0) {
        char id[256];
        strncpy(id, p, 255);
        // trim
        int l = strlen(id);
        while (l > 0 && (id[l-1]==' '||id[l-1]=='\n')) id[--l]='\0';

        if (!s->ids.count(id) || !s->ids[id]) {
            printf("ERROR: id=%s no encontrado\n", id);
            return;
        }
        if (!kdtree_eliminar(&s->arbol, id)) {
            printf("ERROR: id=%s no encontrado\n", id);
            return;
        }
        s->ids[id] = false;
        return;
    }

    //REPORTES_DE
    if (strcmp(cmd, "REPORTES_DE") == 0) {
        char fuente_s[64];
        strncpy(fuente_s, p, 63);
        int l = strlen(fuente_s);
        while (l > 0 && (fuente_s[l-1]==' '||fuente_s[l-1]=='\n')) fuente_s[--l]='\0';

        Fuente f = parse_fuente(fuente_s);

        
        std::vector<const Reporte*> reps;
        std::vector<Nodo*> pila;
        if (s->arbol.raiz) pila.push_back(s->arbol.raiz);
        while (!pila.empty()) {
            Nodo* cur = pila.back(); pila.pop_back();
            if (!cur) continue;
            if (!cur->eliminado && cur->reporte.fuente == f)
                reps.push_back(&cur->reporte);
            pila.push_back(cur->izq);
            pila.push_back(cur->der);
        }

        std::sort(reps.begin(), reps.end(), [](const Reporte* a, const Reporte* b){
            return a->timestamp < b->timestamp;
        });

        for (const Reporte* r : reps)
            printf("%s %s\n", r->id, r->titulo);
        return;
    }

    //REBALANCEAR
    if (strcmp(cmd, "REBALANCEAR") == 0) {
        kdtree_rebalancear(&s->arbol);
        return;
    }
}
