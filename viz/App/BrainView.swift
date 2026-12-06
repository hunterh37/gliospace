import SwiftUI
import RealityKit
import OpenAstroKit

struct BrainView: View {
    @Environment(ExportStore.self) private var store
    @Environment(BrainModel.self) private var model
    @State private var mode = 0
    #if os(visionOS)
    @Environment(\.openWindow) private var openWindow
    @Environment(\.openImmersiveSpace) private var openImmersive
    @Environment(\.dismissImmersiveSpace) private var dismissImmersive
    @State private var immersed = false
    #endif

    var body: some View {
        if !store.has("scan_volume") {
            MissingDataView(what: "scan volume")
        } else {
            VStack(spacing: 8) {
                Picker("View", selection: $mode) {
                    Text("Volume").tag(0)
                    Text("Slices").tag(1)
                }
                .pickerStyle(.segmented)
                if mode == 0 {
                    #if os(visionOS)
                    BrainRealityView(scale: 0.0018)
                    #else
                    BrainRealityView(scale: 0.0025)
                    #endif
                } else {
                    TriPlanarView()
                }
                BrainControls()
                #if os(visionOS)
                HStack {
                    Button("Volume window") { openWindow(id: "brain-volume") }
                    Button(immersed ? "Exit 1:1" : "Immersive 1:1") {
                        Task {
                            if immersed { await dismissImmersive(); immersed = false }
                            else if case .opened = await openImmersive(id: "brain-immersive") { immersed = true }
                        }
                    }
                }
                #endif
            }
            .task(id: store.revision) { await model.loadIfNeeded(store) }
        }
    }
}

struct BrainRealityView: View {
    @Environment(ExportStore.self) private var store
    @Environment(BrainModel.self) private var model
    let scale: Float
    var position: SIMD3<Float> = .zero
    @State private var root = Entity()

    var body: some View {
        let v = RealityView { content in
            root.position = position
            #if os(visionOS)
            root.components.set(InputTargetComponent())
            root.components.set(CollisionComponent(shapes: [.generateBox(size: [0.25, 0.25, 0.25])]))
            #endif
            content.add(root)
        } update: { _ in
            _ = model.revision
            root.children.removeAll()
            root.addChild(model.template.clone(recursive: true))
            root.scale = SIMD3(repeating: scale * model.zoom)
            root.orientation = simd_quatf(angle: model.yaw, axis: [0, 1, 0])
        }
        #if os(iOS)
        v.realityViewCameraControls(.orbit)
        #else
        v
            .gesture(DragGesture().targetedToAnyEntity().onChanged { g in
                model.yaw = model.baseYaw + Float(g.translation.width) * 0.005
            }.onEnded { _ in model.baseYaw = model.yaw })
            .gesture(MagnifyGesture().targetedToAnyEntity().onChanged { g in
                model.zoom = min(4, max(0.3, model.baseZoom * Float(g.magnification)))
            }.onEnded { _ in model.baseZoom = model.zoom })
            .task { await model.loadIfNeeded(store) }
        #endif
    }
}

struct BrainControls: View {
    @Environment(ExportStore.self) private var store
    @Environment(BrainModel.self) private var model

    var body: some View {
        @Bindable var m = model
        VStack(spacing: 6) {
            if m.studies.count > 1 {
                HStack {
                    Text(m.date).monospacedDigit().frame(width: 100, alignment: .leading)
                    Slider(value: Binding(get: { Double(m.index) }, set: { m.index = Int($0.rounded()) }),
                           in: 0...Double(m.studies.count - 1), step: 1) { editing in
                        if !editing { Task { await m.rebuild(store) } }
                    }
                }
            } else {
                Text(m.date).monospacedDigit()
            }
            Picker("Sequence", selection: $m.sequence) {
                ForEach(BrainModel.sequences, id: \.self) { Text(BrainModel.sequenceNames[$0] ?? $0).tag($0) }
            }
            .pickerStyle(.segmented)
            .onChange(of: m.sequence) { Task { await m.rebuild(store) } }
            HStack {
                Text("Window").frame(width: 100, alignment: .leading)
                Slider(value: $m.level, in: 0...200) { editing in
                    if !editing { Task { await m.rebuild(store) } }
                }
            }
            HStack {
                Picker("Cut", selection: $m.cutAxis) {
                    Text("Axial").tag(Volume.Axis.axial)
                    Text("Coronal").tag(Volume.Axis.coronal)
                    Text("Sagittal").tag(Volume.Axis.sagittal)
                }
                .frame(width: 100)
                .onChange(of: m.cutAxis) { Task { await m.rebuild(store) } }
                Slider(value: $m.cutFraction, in: 0.05...1) { editing in
                    if !editing { Task { await m.rebuild(store) } }
                }
            }
            if m.meshAvailable {
                Toggle("H010 FLAIR mesh", isOn: $m.showMesh)
                    .toggleStyle(.button)
                    .onChange(of: m.showMesh) { Task { await m.rebuild(store) } }
            }
            if let msg = m.message { Text(msg).font(.footnote).foregroundStyle(.red) }
        }
    }
}

struct TriPlanarView: View {
    @Environment(BrainModel.self) private var model
    @State private var pos: [Volume.Axis: Double] = [.axial: 0.5, .coronal: 0.5, .sagittal: 0.5]

    var body: some View {
        if let v = model.volume {
            ScrollView {
                VStack(spacing: 12) {
                    ForEach([Volume.Axis.axial, .coronal, .sagittal], id: \.rawValue) { a in plane(v, a) }
                }
            }
        } else {
            ProgressView()
        }
    }

    private func plane(_ v: Volume, _ a: Volume.Axis) -> some View {
        let vox = v.voxelAxis(anatomical: a)
        let count = v.sliceCount(vox)
        let idx = min(count - 1, Int((pos[a] ?? 0.5) * Double(count - 1)))
        let size = v.sliceSize(vox)
        return VStack(alignment: .leading, spacing: 4) {
            Text("\(name(a)) \(idx + 1)/\(count)").font(.headline)
            if let cg = BrainBuilder.grayImage(v.slice(vox, index: idx), size.width, size.height) {
                Image(decorative: cg, scale: 1)
                    .resizable().interpolation(.medium)
                    .aspectRatio(CGFloat(size.width) / CGFloat(size.height), contentMode: .fit)
                    .frame(maxHeight: 260)
            }
            Slider(value: Binding(get: { pos[a] ?? 0.5 }, set: { pos[a] = $0 }), in: 0...1)
        }
    }

    private func name(_ a: Volume.Axis) -> String {
        switch a { case .axial: "Axial"; case .coronal: "Coronal"; case .sagittal: "Sagittal" }
    }
}
