#include <iostream>
int checkStewartBoundaries();
int checkGaurBoundaries();
int main()
{
    const int failures=checkStewartBoundaries()+checkGaurBoundaries();
    std::cout<<"REMAINING_IONIC_BOUNDARIES failures="<<failures<<'\n';
    return failures ? 1 : 0;
}
