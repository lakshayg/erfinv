#include <stdio.h>
#include "ppnd.h"

int main() {
    printf("%.16lf\n", ppnd_f64(0.25));
    printf("%.16lf\n", ppnd_f64(0.001));
    printf("%.16lf\n", ppnd_f64(1e-20));
}
