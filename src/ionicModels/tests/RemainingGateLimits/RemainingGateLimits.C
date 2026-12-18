#include <iostream>
int checkCourtemancheGateLimits();int checkFabbriGateLimits();int checkGaurGateLimits();
int main(){const int failures=checkCourtemancheGateLimits()+checkFabbriGateLimits()+checkGaurGateLimits();std::cout<<"REMAINING_GATE_LIMITS failures="<<failures<<'\n';return failures?1:0;}
