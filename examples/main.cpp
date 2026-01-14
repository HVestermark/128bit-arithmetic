#include <iostream>
#include "uint128.h"
#include "int128.h"
#include "float128.h"

int main()
{
    std::cout << "==== uint128 ====\n";

    uint128 a = 1234567890123456789ULL;
    uint128 b("340282366920938463463374607431768211455"); // 2^128 − 1

    uint128 c = a * 1000 + 42;

    std::cout << "a = " << a << "\n";
    std::cout << "b = " << b << "\n";
    std::cout << "c = a * 1000 + 42 = " << c << "\n";

    std::cout << "c < b : " << (c < b) << "\n\n";


    std::cout << "==== int128 ====\n";

    int128 x = -1234567890123456789LL;
    int128 y("170141183460469231731687303715884105727"); // 2^127 − 1

    int128 z = x + y;

    std::cout << "x = " << x << "\n";
    std::cout << "y = " << y << "\n";
    std::cout << "z = x + y = " << z << "\n";
    std::cout << "abs(x) = " << abs(x) << "\n\n";


    std::cout << "==== float128 ====\n";

    float128 p("3.141592653589793238462643383279502884");
    float128 q("2.718281828459045235360287471352662497");

    float128 r = p * q;
    float128 s = r / p;

    std::cout << "p = " << p << "\n";
    std::cout << "q = " << q << "\n";
    std::cout << "r = p * q = " << r << "\n";
    std::cout << "s = r / p = " << s << "\n";

    std::cout << "\nDone.\n";
    return 0;
}
