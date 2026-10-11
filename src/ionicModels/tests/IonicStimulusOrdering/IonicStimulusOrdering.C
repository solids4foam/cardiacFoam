/*---------------------------------------------------------------------------*\
License
    This file is part of cardiacFoam.
\*---------------------------------------------------------------------------*/
#include <iostream>
#include <exception>
#include <string>

void checkCourtemancheHost();
void checkCourtemancheCuda();
void checkToRORdHost();
void checkToRORdCuda();
void checkTrovatoHost();
void checkTrovatoCuda();

int main(int argc, char** argv)
{
    const bool hostOnly = argc == 2 && std::string(argv[1]) == "--host-only";
    const bool cudaOnly = argc == 2 && std::string(argv[1]) == "--cuda-only";
    if (argc != 1 && !hostOnly && !cudaOnly)
    {
        std::cerr << "Usage: testIonicStimulusOrdering [--host-only | --cuda-only]\n";
        return 2;
    }
    struct ModelChecks
    {
        const char* name;
        void (*host)();
        void (*cuda)();
    };
    const ModelChecks models[] =
    {
        {"Courtemanche",checkCourtemancheHost,checkCourtemancheCuda},
        {"ToRORd_dynCl",checkToRORdHost,checkToRORdCuda},
        {"Trovato",checkTrovatoHost,checkTrovatoCuda}
    };
    int failed = 0;
    // Default execution requires every host check to pass before GPU access.
    // CUDA-only mode explicitly diagnoses baseline kernels with known host defects.
    if (!cudaOnly)
    {
        for (const auto& model : models)
        {
            try { model.host(); }
            catch (const std::exception& e)
            {
                std::cerr << "IONIC_STIMULUS_HOST_FAIL model=" << model.name << ' ' << e.what() << '\n';
                ++failed;
            }
        }
        if (failed) return 1;
        std::cout << "IONIC_STIMULUS_ORDERING_HOST_PASS\n";
        if (hostOnly) return 0;
    }
    for (const auto& model : models)
    {
        try { model.cuda(); }
        catch (const std::exception& e)
        {
            std::cerr << "IONIC_STIMULUS_CUDA_FAIL model=" << model.name << ' ' << e.what() << '\n';
            ++failed;
        }
    }
    if (failed) return 1;
    std::cout << (cudaOnly ? "IONIC_STIMULUS_ORDERING_CUDA_PASS\n"
        : "IONIC_STIMULUS_ORDERING_PASS\n");
    return 0;
}
