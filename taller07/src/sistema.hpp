#pragma once
#include "arbol.hpp"
#include <unordered_map>
#include <vector>
#include <string>

struct Sistema {
    KDTree                                     arbol;
    std::unordered_map<std::string, bool>      ids;          // id → existe
    std::vector<std::pair<std::string,long>>   insercion;    // orden en que se incertan
};

void sistema_init(Sistema* s);
void sistema_destroy(Sistema* s);
void sistema_procesar(Sistema* s, const char* linea);
