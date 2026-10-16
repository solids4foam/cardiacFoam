#include <iostream>
int checkTWorldGhkLimits();int checkToRORdGhkLimits();
int main(){const int failures=checkTWorldGhkLimits()+checkToRORdGhkLimits();std::cout<<"ESTABLISHED_GHK_LIMITS failures="<<failures<<'\n';return failures?1:0;}
