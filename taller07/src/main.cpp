#include "sistema.hpp"
#include <cstdio>
#include <cstring>

int main() {
    Sistema s;
    sistema_init(&s);

    char linea[8192];
    while (fgets(linea, sizeof(linea), stdin)) {
        // Skip comentarios vacios
        int i = 0;
        while (linea[i] == ' ' || linea[i] == '\t') i++;
        if (linea[i] == '\0' || linea[i] == '\n' || linea[i] == '#') continue;
        sistema_procesar(&s, linea);
    }

    sistema_destroy(&s);
    return 0;
}
