#pragma once
#include "../IonicGhkBoundary/GhkBoundaryHarness.H"
#include <utility>
namespace gateLimitTest
{
// Independent long-double references: neither production helpers nor series.
inline long double ratio(long double x) { return x==0 ? 1 : x/std::expm1(x); }
inline std::vector<double> points(const std::vector<std::pair<double,double>>& centers)
{
    std::vector<double> result;
    for(const auto& item:centers)
    {
        const double center=item.first,width=1e-4*item.second;
        result.push_back(center);
        for(double sign:{-1.0,1.0})
        {
            result.push_back(std::nextafter(center,center+sign));
            for(double dx:{1e-14,1e-10,1e-8,1e-6})result.push_back(center+sign*dx);
            const double edge=center+sign*width;
            result.insert(result.end(),{std::nextafter(edge,-1000.0),edge,std::nextafter(edge,1000.0)});
        }
    }
    return result;
}
template<class Model> int run(const std::vector<double>& voltages)
{
    int failures=0;
    for(int backend=0;backend<3;++backend)
    {
        try { ghkBoundaryTest::run<Model>(backend,voltages); }
        catch(const std::exception&error)
        { std::cerr<<"GATE_LIMIT_FAIL model="<<Model::name()<<" backend="<<backend<<" "<<error.what()<<'\n';++failures; }
    }
    return failures;
}
}
