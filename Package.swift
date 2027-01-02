// swift-tools-version: 5.9
// Caracal — Soft-Decision, Zero-Corner 3D Fiducial Markers & Camera Metrology (SwiftPM)
// Single unified CARACAL_1.0 target across iOS, macOS, tvOS, watchOS, and visionOS.

import PackageDescription

// A local source checkout lets the printer and reader share a wire format.
let bobcat: Package.Dependency
if let path = Context.environment["CARACAL_BOBCAT_DIR"], !path.isEmpty {
    bobcat = .package(name: "bobcat", path: path)
} else {
    bobcat = .package(url: "https://github.com/catid/bobcat.git",
                      revision: "8a5f8ccc7208289f8b54ed353759292c1b8ce47e")
}

let package = Package(
    name: "Caracal",
    platforms: [
        .iOS("14.0"),
        .macOS("11.0"),
        .tvOS("14.0"),
        .watchOS(.v7),
        .visionOS("1.0"),
    ],
    products: [
        .library(
            name: "Caracal",
            targets: ["Caracal"]
        ),
    ],
    dependencies: [
        bobcat,
    ],
    targets: [
        .target(
            name: "Caracal",
            dependencies: [
                .product(name: "Bobcat", package: "bobcat"),
            ],
            path: ".",
            exclude: [
                "AGENTS.md",
                "CMakeLists.txt",
                "License.md",
                "PATENTS.md",
                "README.md",
                "abi",
                "bindings",
                "cmake",
                "docs",
                "fuzz",
                "math.md",
                "math_details.md",
                "proofs",
                "scripts",
                "src/caracal.exports",
                "src/caracal.map",
                "src/caracal/fwht_wasm_simd128.cpp",
                "src/caracal_xr/xr_wasm_simd128.cpp",
                "tests",
                "tools",
            ],
            sources: [
                "src/caracal_sc2.cpp",
                "src/caracal/api.cpp",
                "src/caracal/position.cpp",
                "src/caracal/calibrate.cpp",
                "src/caracal/render.cpp",
                "src/caracal/code.cpp",
                "src/caracal/detect.cpp",
                "src/caracal/blur.cpp",
                "src/caracal/mesh.cpp",
                "src/caracal/pose.cpp",
                "src/caracal/fwht_scalar.cpp",
                "src/caracal_xr/xr_api.cpp",
                "src/caracal_xr/layout.cpp",
                "src/caracal_xr/check.cpp",
                "src/caracal_xr/print.cpp",
                "src/caracal_xr/decode.cpp",
                "src/caracal_xr/xr_scalar.cpp",
                "src/caracal_xr/photometry.cpp",
                "src/caracal_xr/edges.cpp",
                "src/caracal_xr/lattice.cpp",
                "src/caracal_xr/acquire.cpp",
                "src/caracal_xr/refine.cpp",
                "src/caracal_data/data_api.cpp",
                "src/caracal_data/data_print.cpp",
                "src/caracal_data/data_vision.cpp",
                "src/caracal/fwht_avx2.cpp",
                "src/caracal_xr/xr_avx2.cpp",
                "src/caracal/fwht_avx512.cpp",
                "src/caracal_xr/xr_avx512.cpp",
                "src/caracal/fwht_neon.cpp",
                "src/caracal_xr/xr_neon.cpp",
            ],
            publicHeadersPath: "include/caracal",
            cSettings: [
                .headerSearchPath("include"),
                .headerSearchPath("src"),
                .define("BOBCAT_STATIC"),
            ],
            cxxSettings: [
                .headerSearchPath("include"),
                .headerSearchPath("src"),
                .define("BOBCAT_STATIC"),
            ],
            linkerSettings: [
                .linkedLibrary("m", .when(platforms: [.linux])),
            ]
        ),
        .testTarget(
            name: "CaracalTests",
            dependencies: ["Caracal"],
            path: "tests/swift"
        ),
    ],
    cLanguageStandard: .c99,
    cxxLanguageStandard: .cxx20
)
