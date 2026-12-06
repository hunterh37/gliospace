import SwiftUI
import RealityKit
import OpenAstroKit

struct ScanSceneView: View {
    @Environment(ExportStore.self) private var store
    @State private var studies: [(study: String, files: [String: ScanFile])] = []
    @State private var index = 0
    @State private var showBrain = true
    @State private var showFlair = true
    @State private var root = Entity()
    @State private var origin: SIMD3<Float>?

    var body: some View {
        if !store.has("H010") {
            MissingDataView(what: "scan")
        } else {
            VStack(spacing: 6) {
                viewer
                if studies.count > 1 {
                    Slider(value: Binding(get: { Double(index) }, set: { index = Int($0.rounded()); rebuild() }),
                           in: 0...Double(studies.count - 1), step: 1)
                }
                HStack {
                    Text(studies.indices.contains(index) ? studies[index].study : "").monospacedDigit()
                    Spacer()
                    Toggle("Brain", isOn: $showBrain).onChange(of: showBrain) { rebuild() }
                    Toggle("FLAIR", isOn: $showFlair).onChange(of: showFlair) { rebuild() }
                }
                .toggleStyle(.button)
            }
            .task { studies = store.scanStudies(); index = max(0, studies.count - 1); rebuild() }
        }
    }

    @ViewBuilder private var viewer: some View {
        let v = RealityView { content in content.add(root) }
        #if os(iOS)
        v.realityViewCameraControls(.orbit)
        #else
        v
        #endif
    }

    private func rebuild() {
        guard studies.indices.contains(index) else { return }
        root.children.removeAll()
        let files = studies[index].files
        if origin == nil, let f = studies.first?.files["brain"], let m = try? store.loadMesh(f) { origin = m.center }
        let center = origin ?? .zero
        let scale: Float = 0.004   // mm to m at 4x; 1:1 would be 0.001
        func add(_ label: String, _ color: UIColor, alpha: CGFloat) {
            guard let f = files[label], let m = try? store.loadMesh(f), let mesh = MeshBuilders.scan(m, center: center, scale: scale) else { return }
            var mat = PhysicallyBasedMaterial()
            mat.baseColor = .init(tint: color.withAlphaComponent(alpha))
            mat.blending = .transparent(opacity: .init(floatLiteral: Float(alpha)))
            mat.roughness = 0.6
            root.addChild(ModelEntity(mesh: mesh, materials: [mat]))
        }
        if showBrain { add("brain", UIColor(white: 0.85, alpha: 1), alpha: 0.25) }
        if showFlair { add("flair", UIColor.systemOrange, alpha: 0.9) }
    }
}
