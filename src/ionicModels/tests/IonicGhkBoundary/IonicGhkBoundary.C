/*---------------------------------------------------------------------------*\
    Targeted removable-limit checks for scalar, batched and CUDA ionic models.
\*---------------------------------------------------------------------------*/
#include <exception>
#include <iostream>
#include <string>

void checkTnnpGhk(int backend);
void checkTrovatoGhk(int backend);

int main(int argc, char** argv)
{
    const bool hostOnly = argc == 2 && std::string(argv[1]) == "--host-only";
    const bool cudaOnly = argc == 2 && std::string(argv[1]) == "--cuda-only";
    if (argc != 1 && !hostOnly && !cudaOnly)
    {
        std::cerr << "Usage: testIonicGhkBoundary [--host-only | --cuda-only]\n";
        return 2;
    }
    int failures = 0;
    for (int backend = 0; backend < 3; ++backend)
    {
        if ((hostOnly && backend == 2) || (cudaOnly && backend != 2)) continue;
        for (auto check : {checkTnnpGhk, checkTrovatoGhk})
        {
            try { check(backend); }
            catch (const std::exception& error)
            {
                std::cerr << "GHK_BOUNDARY_FAIL backend=" << backend
                    << ' ' << error.what() << '\n';
                ++failures;
            }
        }
    }
    if (failures) return 1;
    std::cout << "IONIC_GHK_BOUNDARY_PASS\n";
}
