#pragma once

// Scene-selected matrix assembly. Registration never replaces a SOFA default.
#include "CheckedAccumulator.h"
#include <sofa/component/linearsystem/MatrixLinearSystem.inl>
#include <sofa/core/ObjectFactory.h>
#include <sofa/linearalgebra/FullVector.h>
#include <memory>

namespace checked_assembly
{
using NativeSystem = ls::MatrixLinearSystem<Matrix, sofa::linearalgebra::FullVector<double>>;
using Dispatcher = ls::CreateMatrixDispatcher<stiffness>;

class WriterFactory final : public Dispatcher
{
    using Ptr = ls::BaseAssemblingMatrixAccumulator<stiffness>::SPtr;
    std::unique_ptr<Dispatcher> native;
public:
    explicit WriterFactory(std::unique_ptr<Dispatcher> original) : native(std::move(original)) {}
    Ptr createLocalMappedMatrix() override { return native->createLocalMappedMatrix(); }
    Ptr createLocalMatrixWithIndexChecking() const override { return native->createLocalMatrix(true); }
    Ptr createLocalMatrix() const override { return sofa::core::objectmodel::New<CheckedAccumulator>(); }
};

class CheckedMatrixLinearSystem final : public NativeSystem
{
public:
    SOFA_CLASS(CheckedMatrixLinearSystem, NativeSystem);
    sofa::Data<unsigned> d_limit, d_reused, d_learned, d_fallback;

    CheckedMatrixLinearSystem()
        : d_limit(initData(&d_limit, 1048576u, "maxCachedBlocks", "Hint limit per local stiffness writer. Zero uses native writes."))
        , d_reused(initData(&d_reused, 0u, "reusedBlocks", "Validated hints on the last assembly"))
        , d_learned(initData(&d_learned, 0u, "learnedBlocks", "Newly resolved destinations on the last assembly"))
        , d_fallback(initData(&d_fallback, 0u, "fallbackBlocks", "3x3 calls forwarded to the native writer on the last assembly"))
    {
        d_reused.setReadOnly(true);
        d_learned.setReadOnly(true);
        d_fallback.setReadOnly(true);
    }

protected:
    void makeCreateDispatcher() override
    {
        NativeSystem::makeCreateDispatcher();
        auto& factory = std::get<std::unique_ptr<Dispatcher>>(m_createDispatcher);
        factory = std::make_unique<WriterFactory>(std::move(factory));
    }

    template<class Callback>
    void eachWriter(Callback callback)
    {
        for (auto& [object, pairs] : getLocalMatrixMap<stiffness>().componentLocalMatrix)
            for (auto& [states, matrix] : pairs)
                if (auto* writer = dynamic_cast<CheckedAccumulator*>(matrix))
                    callback(*writer);
    }

    void assembleSystem(const sofa::core::MechanicalParams* params) override
    {
        // Forward all factor handling and projection to the stock system.
        const auto limit = d_limit.getValue();
        eachWriter([limit](CheckedAccumulator& writer) { writer.beginAssembly(limit); });
        NativeSystem::assembleSystem(params);
        CheckedAccumulator::Counts total{};
        eachWriter([&](const CheckedAccumulator& writer) {
            total.reused += writer.counts.reused;
            total.learned += writer.counts.learned;
            total.fallback += writer.counts.fallback;
        });
        d_reused.setValue(total.reused);
        d_learned.setValue(total.learned);
        d_fallback.setValue(total.fallback);
    }
};
}
