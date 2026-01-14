
# 128-bit numeric types for C++

This repository provides three closely related C++ types:

- **uint128** – portable 128-bit unsigned integer
- **int128** – portable 128-bit signed integer (two’s complement), built on `uint128`
- **float128** – IEEE 754 style binary128 floating point, built on `uint128` and `int128`

Each type has its own user manual and API reference in the `docs` directory.

---

## Dependency graph

- `uint128` has no dependencies
- `int128` depends on `uint128`
- `float128` depends on both `uint128` and `int128`

So the relationship is:

float128 → int128 → uint128   
float128 → uint128  

---

## Repository layout

include/  
	uint128.h  
	int128.h  
	float128.h  

docs/  
	uint128.pdf  
	int128.pdf  
	float128.pdf  

examples/  
	main.cpp  

All three libraries are **header only**. There is no `src` directory and no library to link.

---

## Using the library

To use the classes, add the `include` directory to your compiler include path and include the headers you need.

example.cpp  
#include "uint128.h"  
#include "int128.h"  
#include "float128.h"  

## Example

The examples/main.cpp file demonstrates all three classes. A minimal illustration looks like this:

#include <iostream>  
#include "uint128.h"  
#include "int128.h"  
#include "float128.h"  

int main()  
{  
    uint128 u = uint128(1) << 100;  
    int128  i = -123456789;  
    float128 x("3.141592653589793238462643383279502884");  
	
    float128 y = sqrt(x) + float128(1) / x;  

    std::cout << "uint128  = " << u << "\n";
    std::cout << "int128   = " << i << "\n";
    std::cout << "float128 = " << y.toString() << "\n";

}

## Documentation

The PDF manuals in the docs directory contain full API references and usage details:  
	•	docs/uint128.pdf  
	•	docs/int128.pdf  
	•	docs/float128.pdf  

These documents describe:  
	•	Public interfaces  
	•	Arithmetic and conversion rules  
	•	Special cases and error handling  
	•	Internal design notes  

# License
This project is released under the MIT License (see LICENSE).

A commercial / sublicensing option is available for organizations or vendors that wish to obtain an alternative license permitting sale or sublicensing under different terms. For commercial licensing inquiries, please contact: https://www.hvks.com/license.html.

# Additional information is available at www.hvks.com
and under the arbitrary precision page: https://hvks.com/Numerical/arbitrary_precision.html

Contact information
Email: hve@hvks.com
