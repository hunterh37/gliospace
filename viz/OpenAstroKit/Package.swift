// swift-tools-version: 6.0
import PackageDescription

let package = Package(
    name: "OpenAstroKit",
    platforms: [.iOS("26.0"), .visionOS("26.0"), .macOS("14.0")],
    products: [.library(name: "OpenAstroKit", targets: ["OpenAstroKit"])],
    targets: [
        .target(name: "OpenAstroKit", swiftSettings: [.swiftLanguageMode(.v5)]),
        .testTarget(name: "OpenAstroKitTests", dependencies: ["OpenAstroKit"],
                    swiftSettings: [.swiftLanguageMode(.v5)]),
    ]
)
