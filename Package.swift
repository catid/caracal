// swift-tools-version: 5.9
// Caracal — Soft-Decision, Zero-Corner 3D Fiducial Markers (Swift Package Manager)
// Uses standard per-file target attributes so remote Git URL dependencies build directly in Xcode and SwiftPM.

import PackageDescription

let package = Package(
    name: "Caracal",
    platforms: [
        .iOS(.v14),
        .macOS(.v11),
        .tvOS(.v14),
        .watchOS(.v7),
        .visionOS(.v1),
    ],
    products: [
        .library(
            name: "Caracal",
            targets: ["Caracal"]
        ),
    ],
    targets: [
        .target(
            name: "Caracal",
            path: ".",
            exclude: [
                "CMakeLists.txt",
                "License.md",
                "README.md",
                "cmake",
                "docs",
                "scripts",
                "src/caracal.exports",
                "src/caracal.map",
                "tests",
                "tools",
            ],
            sources: [
                "src/caracal/api.cpp",
                "src/caracal/position.cpp",
                "src/caracal/calibrate.cpp",
                "src/caracal/render.cpp",
                "src/caracal/nested/code.cpp",
                "src/caracal/nested/reader.cpp",
                "src/caracal/nested/quad.cpp",
                "src/caracal/nested/mesh.cpp",
                "src/caracal/nested/coarse.cpp",
                "src/caracal/nested/fwht.cpp",
                "src/caracal/nested/avx2.cpp",
                "src/caracal/nested/avx512.cpp",
                "src/caracal/nested/neon.cpp",
                "src/caracal/code.cpp",
                "src/caracal/detect.cpp",
                "src/caracal/mesh.cpp",
                "src/caracal/pose.cpp",
                "src/caracal/fwht_scalar.cpp",
                "src/caracal/fwht_avx2.cpp",
                "src/caracal/fwht_avx512.cpp",
                "src/caracal/fwht_neon.cpp",
            ],
            publicHeadersPath: "include/caracal",
            cSettings: [
                .headerSearchPath("include"),
                .headerSearchPath("src"),
            ],
            cxxSettings: [
                .headerSearchPath("include"),
                .headerSearchPath("src"),
            ]
        ),
    ],
    cLanguageStandard: .c99,
    cxxLanguageStandard: .cxx20
)
