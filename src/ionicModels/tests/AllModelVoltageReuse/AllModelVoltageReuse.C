#include <exception>
#include <iostream>
void checkCourtemancheReuse();
void checkPerisYagueReuse();
void checkStewartReuse();
void checkGaurReuse();
void checkGrandiReuse();
void checkFabbriReuse();
void checkBuenoOrovioReuse();
void checkAlievPanfilovReuse();
int main()
{
    int failures=0;
    const auto attempt=[&](const char* model,void (*test)())
    {
        try { test(); }
        catch(const std::exception& error)
        {
            ++failures;
            std::cerr<<"MODEL_VOLTAGE_REUSE_FAIL model="<<model<<" error="<<error.what()<<'\n';
        }
    };
    attempt("Courtemanche",checkCourtemancheReuse);
    attempt("PerisYague",checkPerisYagueReuse);
    attempt("Stewart",checkStewartReuse);
    attempt("Gaur",checkGaurReuse);
    attempt("Grandi",checkGrandiReuse);
    attempt("Fabbri",checkFabbriReuse);
    attempt("BuenoOrovio",checkBuenoOrovioReuse);
    attempt("AlievPanfilov",checkAlievPanfilovReuse);
    std::cout<<"ALL_MODEL_VOLTAGE_REUSE failures="<<failures<<'\n';
    return failures ? 1 : 0;
}
