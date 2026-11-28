using CRNSynthesizer
using Test, TestItems, TestItemRunner
using Aqua
using JET

@testset "Aqua" Aqua.test_all(CRNSynthesizer; ambiguities = false, persistent_tasks = false)
@testset "JET" JET.test_package(CRNSynthesizer; target_modules = [CRNSynthesizer])
@run_package_tests
