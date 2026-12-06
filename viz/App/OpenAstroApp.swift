import SwiftUI

@main
struct OpenAstroApp: App {
    @State private var store = ExportStore()
    @State private var brain = BrainModel()

    init() { BarTarget.registerComponent() }

    var body: some Scene {
        mainScene
        #if os(visionOS)
        volumeScene
        immersiveScene
        #endif
    }

    #if os(visionOS)
    private var mainScene: some Scene {
        WindowGroup {
            RootView().environment(store).environment(brain)
        }
        .defaultSize(width: 1200, height: 800)
    }

    private var volumeScene: some Scene {
        WindowGroup(id: "brain-volume") {
            BrainRealityView(scale: 0.0018).environment(store).environment(brain)
        }
        .windowStyle(.volumetric)
        .defaultSize(width: 0.6, height: 0.6, depth: 0.6, in: .meters)
    }

    private var immersiveScene: some Scene {
        ImmersiveSpace(id: "brain-immersive") {
            BrainRealityView(scale: 0.001, position: [0, 1.3, -1.0]).environment(store).environment(brain)
        }
        .immersionStyle(selection: .constant(.mixed), in: .mixed)
    }
    #else
    private var mainScene: some Scene {
        WindowGroup {
            RootView().environment(store).environment(brain)
        }
    }
    #endif
}
