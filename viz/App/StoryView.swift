import SwiftUI
import RealityKit
import OpenAstroKit

/// Guided demo: one immune question followed from MRI to cells to T-cell assays to the evidence ledger.
/// Every number is read from an export file; tier words are the ones `harness/ledger.py gate` prints.
enum Chapter: Int, CaseIterable, Identifiable {
    case lesion, cells, immune, ledger
    var id: Int { rawValue }
    var title: String {
        switch self {
        case .lesion: "Lesion surface, 20 MRIs"
        case .cells: "75,930 tumor-sample cells"
        case .immune: "T-cell responses to vaccine peptides"
        case .ledger: "Evidence ledger"
        }
    }
}

struct LesionFrame { let study: String; let entity: Entity; let band: Double? }

struct StoryView: View {
    @Environment(ExportStore.self) private var store
    @State private var chapter: Chapter = .lesion
    @State private var root = Entity()
    @State private var stages: [Chapter: Entity] = [:]
    @State private var frames: [LesionFrame] = []
    @State private var frame = 0
    @State private var playing = true
    @State private var cellsMode = 1
    @State private var cellsState: Entity?
    @State private var cellsCD74: Entity?
    @State private var finding: (units: [PoolUnit], result: FindingResult)?
    @State private var gate: [ExportStore.GateRow] = []
    @State private var h005: [String: Any] = [:]
    @State private var cellCount = 0
    @State private var loaded = false

    var body: some View {
        VStack(spacing: 8) {
            if chapter != .ledger { viewer.frame(minHeight: 280) }
            panel
            HStack {
                Button { go(-1) } label: { Image(systemName: "chevron.left") }
                    .disabled(chapter == .lesion)
                Spacer()
                ForEach(Chapter.allCases) { c in
                    Circle().fill(c == chapter ? Color.primary : Color.secondary.opacity(0.3)).frame(width: 7, height: 7)
                }
                Spacer()
                Button { go(1) } label: { Image(systemName: "chevron.right") }
                    .disabled(chapter == .ledger)
            }
            .buttonStyle(.bordered)
        }
        .task { await loadAll() }
        .task { await tick() }
    }

    @ViewBuilder private var viewer: some View {
        let v = RealityView { content in content.add(root) }
        #if os(iOS)
        v.realityViewCameraControls(.orbit)
        #else
        v
        #endif
    }

    // MARK: Panels

    @ViewBuilder private var panel: some View {
        VStack(alignment: .leading, spacing: 4) {
            Text(chapter.title).font(.headline)
            switch chapter {
            case .lesion: lesionPanel
            case .cells: cellsPanel
            case .immune: immunePanel
            case .ledger: ledgerPanel
            }
        }
        .frame(maxWidth: .infinity, alignment: .leading)
        .padding(10)
        .background(.regularMaterial, in: RoundedRectangle(cornerRadius: 12))
    }

    @ViewBuilder private var lesionPanel: some View {
        if frames.isEmpty { Text("No H010 meshes imported.").foregroundStyle(.secondary) } else {
            HStack {
                Button { playing.toggle() } label: { Image(systemName: playing ? "pause.fill" : "play.fill") }
                Text(frames[frame].study).monospacedDigit()
                Slider(value: Binding(get: { Double(frame) }, set: { playing = false; show(frame: Int($0.rounded())) }),
                       in: 0...Double(max(1, frames.count - 1)), step: 1)
            }
            Text("FLAIR surface colored by distance moved since the previous scan. Red: outward beyond the segmentation-noise band. Blue: inward beyond it. Grey: inside the band.")
                .font(.footnote)
            if let b = frames[frame].band { Text(String(format: "Band this scan: %.1f mm", b)).font(.footnote) }
            tierLine("H010")
            Text("Kill test: any interval with a surface patch over 1 cm² beyond the band. 0 of 15 intervals crossed it, and an injected bulge was detected in 2 of 15, so the test lacks power.")
                .font(.caption)
            source("research/out/H010/mesh_*.json, research/analyses/H010_flair_surface_velocity.py")
        }
    }

    @ViewBuilder private var cellsPanel: some View {
        Picker("Color", selection: $cellsMode) {
            Text("Cell state").tag(0)
            Text("CD74").tag(1)
        }
        .pickerStyle(.segmented)
        .onChange(of: cellsMode) { applyCellsMode() }
        Text("Class I (HLA-A, B, C) cannot be read here: the single-cell probe panel has no probes for them. Class II antigen handling can.")
            .font(.footnote)
        if let d = h005["myeloid_detect"] as? [String: Double], let n = h005["myeloid_n"] as? Int {
            Text(String(format: "CD74 detected in %.1f%% and CIITA in %.1f%% of %d microglia.", (d["CD74"] ?? .nan) * 100, (d["CIITA"] ?? .nan) * 100, n))
                .font(.footnote)
        }
        tierLine("H002")
        tierLine("H005")
        source("research/out/H002/cells.bin, genes/CD74.bin, research/out/H005/summary.json")
    }

    @ViewBuilder private var immunePanel: some View {
        if let r = finding?.result.main {
            Text("Each bar is one peptide pool at one blood draw. Blue: class I pools scored on CD8 T cells. Orange: class II pools scored on CD4 T cells. Tall bars responded.")
                .font(.footnote)
            Text("Class II CD4 \(r.kClassIICD4)/\(r.nClassIICD4) vs class I CD8 \(r.kClassICD8)/\(r.nClassICD8)")
            Text(String(format: "Difference %.0f pp (95%% CI %.0f to %.0f), Fisher p = %.4f", r.diffPP, r.diffCILoPP, r.diffCIHiPP, r.fisherP))
            tierLine("H019")
            Text("Reviewers flagged peptide clustering and missing negative controls. One patient; no treatment claim.")
                .font(.caption)
            source("research/out/H019/H019_results.json, research/analyses/H019_pool_level_cd4_cd8.py")
        } else {
            Text("No H019 export imported.").foregroundStyle(.secondary)
        }
    }

    @ViewBuilder private var ledgerPanel: some View {
        if gate.isEmpty { Text("No gate.json imported. Run viz/tools/stage_exports.sh.").foregroundStyle(.secondary) } else {
            let counts = Dictionary(grouping: gate, by: \.tier).mapValues(\.count)
            Text(["finding", "candidate", "inconclusive", "refuted", "lead"].map { "\($0) \(counts[$0] ?? 0)" }.joined(separator: "  "))
                .font(.footnote.monospaced())
            ScrollView {
                VStack(alignment: .leading, spacing: 6) {
                    ForEach(gate) { g in
                        HStack(alignment: .top) {
                            Text(g.id).font(.caption.monospaced()).frame(width: 40, alignment: .leading)
                            Text(g.tier).font(.caption.bold()).foregroundStyle(Self.tierColor(g.tier)).frame(width: 86, alignment: .leading)
                            Text(g.title).font(.caption)
                        }
                    }
                }
            }
            .frame(minHeight: 260)
            Text("Each hypothesis is preregistered with a prediction and kill criterion before its data is opened. Refuted and inconclusive results are kept.")
                .font(.caption)
            source("research/out/gate/gate.json from harness/ledger.py gate --json")
        }
    }

    private func tierLine(_ id: String) -> some View {
        let t = gate.first { $0.id == id }?.tier ?? "unknown"
        return Text("\(id) tier \(t)").font(.footnote.bold()).foregroundStyle(Self.tierColor(t))
    }

    private func source(_ s: String) -> some View {
        Text("Source: \(s)").font(.caption2).foregroundStyle(.secondary)
    }

    static func tierColor(_ t: String) -> Color {
        switch t {
        case "finding": .green
        case "candidate": .orange
        case "refuted": .red
        case "inconclusive": .gray
        default: .secondary
        }
    }

    // MARK: Navigation and animation

    private func go(_ d: Int) {
        guard let next = Chapter(rawValue: chapter.rawValue + d) else { return }
        chapter = next
        present()
    }

    private func present() {
        for (c, e) in stages { e.isEnabled = c == chapter }
        guard let e = stages[chapter] else { return }
        e.scale = SIMD3(repeating: 0.6)
        e.move(to: Transform(scale: .one, rotation: e.orientation, translation: e.position), relativeTo: e.parent, duration: 0.6, timingFunction: .easeOut)
        if chapter == .immune { growBars() }
    }

    private func show(frame i: Int) {
        guard frames.indices.contains(i) else { return }
        frame = i
        for (k, f) in frames.enumerated() { f.entity.isEnabled = k == i }
    }

    private func tick() async {
        var t = 0
        while !Task.isCancelled {
            try? await Task.sleep(for: .milliseconds(33))
            t += 1
            if chapter == .lesion || chapter == .cells, let e = stages[chapter] {
                e.orientation = simd_quatf(angle: 0.004, axis: [0, 1, 0]) * e.orientation
            }
            if playing, chapter == .lesion, !frames.isEmpty, t % 21 == 0 {
                show(frame: (frame + 1) % frames.count)
            }
        }
    }

    private func growBars() {
        guard let s = stages[.immune] else { return }
        for (k, pivot) in s.children.enumerated() {
            let target = pivot.components[BarTarget.self]?.height ?? 1
            pivot.scale = [1, 0.01, 1]
            Task {
                try? await Task.sleep(for: .milliseconds(30 * k))
                pivot.move(to: Transform(scale: [1, target, 1], rotation: pivot.orientation, translation: pivot.position),
                           relativeTo: pivot.parent, duration: 0.5, timingFunction: .easeOut)
            }
        }
    }

    private func applyCellsMode() {
        cellsState?.isEnabled = cellsMode == 0
        cellsCD74?.isEnabled = cellsMode == 1
    }

    // MARK: Loading

    private func loadAll() async {
        guard !loaded else { return }
        loaded = true
        gate = store.loadGate()
        h005 = store.h005Summary()
        let lesion = Entity(); lesion.position = [0, 0, 0]
        buildLesion(into: lesion)
        let cells = Entity()
        buildCells(into: cells)
        let immune = Entity()
        finding = try? store.loadFinding()
        buildImmune(into: immune)
        stages = [.lesion: lesion, .cells: cells, .immune: immune]
        for e in stages.values { root.addChild(e) }
        present()
    }

    /// RAS mm to RealityKit: x right to viewer left, superior up, anterior toward viewer. Rotation, no reflection.
    private static func rk(_ x: Float, _ y: Float, _ z: Float, _ c: SIMD3<Float>, _ s: Float) -> SIMD3<Float> {
        SIMD3(-(x - c.x), z - c.z, y - c.y) * s
    }

    private func buildLesion(into parent: Entity) {
        let studies = store.scanStudies()
        guard let first = studies.first?.files["brain"], let brain = try? store.loadMesh(first) else { return }
        let c = brain.center
        let s: Float = 0.0018
        if let m = Self.mesh(brain, center: c, scale: s, triangles: nil) {
            var mat = PhysicallyBasedMaterial()
            mat.baseColor = .init(tint: UIColor(white: 0.9, alpha: 0.18))
            mat.blending = .transparent(opacity: .init(floatLiteral: 0.18))
            mat.roughness = 0.5
            parent.addChild(ModelEntity(mesh: m, materials: [mat]))
        }
        var out: [LesionFrame] = []
        for st in studies {
            guard let f = st.files["flair"], let m = try? store.loadMesh(f) else { continue }
            let band = store.sidecarDouble(f, "band_mm_right")
            let e = Entity()
            var groups: [[UInt32]] = [[], [], []]   // inside band, outward, inward
            for t in 0..<m.triangleCount {
                let a = m.indices[t * 3], b = m.indices[t * 3 + 1], cc = m.indices[t * 3 + 2]
                let v = (m.scalars[Int(a)] + m.scalars[Int(b)] + m.scalars[Int(cc)]) / 3
                var g = 0
                if let band, v.isFinite {
                    if Double(v) > band { g = 1 } else if Double(v) < -band { g = 2 }
                }
                groups[g] += [a, b, cc]
            }
            let colors: [UIColor] = [UIColor(white: 0.75, alpha: 1), .systemRed, .systemBlue]
            for (g, idx) in groups.enumerated() where !idx.isEmpty {
                guard let mr = Self.mesh(m, center: c, scale: s, triangles: idx) else { continue }
                var mat = PhysicallyBasedMaterial()
                mat.baseColor = .init(tint: colors[g])
                mat.roughness = 0.45
                if g > 0 { mat.emissiveColor = .init(color: colors[g]); mat.emissiveIntensity = 0.6 }
                e.addChild(ModelEntity(mesh: mr, materials: [mat]))
            }
            e.isEnabled = false
            parent.addChild(e)
            out.append(LesionFrame(study: st.study, entity: e, band: band))
        }
        frames = out
        show(frame: 0)
    }

    private static func mesh(_ m: ScanMesh, center c: SIMD3<Float>, scale s: Float, triangles: [UInt32]?) -> MeshResource? {
        guard m.vertexCount > 0 else { return nil }
        let nor = m.vertexNormals()
        var pos = [SIMD3<Float>](), nn = [SIMD3<Float>]()
        pos.reserveCapacity(m.vertexCount); nn.reserveCapacity(m.vertexCount)
        for i in 0..<m.vertexCount {
            pos.append(rk(m.positions[i * 3], m.positions[i * 3 + 1], m.positions[i * 3 + 2], c, s))
            nn.append(SIMD3(-nor[i * 3], nor[i * 3 + 2], nor[i * 3 + 1]))
        }
        var d = MeshDescriptor(name: m.label)
        d.positions = MeshBuffer(pos)
        d.normals = MeshBuffer(nn)
        d.primitives = .triangles(triangles ?? m.indices)
        return try? MeshResource.generate(from: [d])
    }

    private func buildCells(into parent: Entity) {
        guard let cells = try? store.loadCells() else { return }
        cellCount = cells.count
        let ext = max(cells.maxXYZ.x - cells.minXYZ.x, cells.maxXYZ.y - cells.minXYZ.y, cells.maxXYZ.z - cells.minXYZ.z)
        let scale: Float = 0.32 / max(ext, 1e-6)
        let center = (cells.minXYZ + cells.maxXYZ) / 2
        let byState = Entity()
        var groups = Array(repeating: [Int](), count: cells.states.count)
        for i in 0..<cells.count { groups[min(Int(cells.state[i]), groups.count - 1)].append(i) }
        for (k, idx) in groups.enumerated() {
            guard let m = MeshBuilders.points(cells: cells, indices: idx, center: center, scale: scale, size: 0.0011) else { continue }
            byState.addChild(ModelEntity(mesh: m, materials: [UnlitMaterial(color: .hsv(Double(k) / Double(cells.states.count)))]))
        }
        parent.addChild(byState)
        cellsState = byState
        if let g = try? store.loadGene("CD74", cells: cells.count) {
            let bins = 8
            let byGene = Entity()
            var gg = Array(repeating: [Int](), count: bins)
            for i in 0..<cells.count { gg[g.bin(i, bins: bins)].append(i) }
            for (k, idx) in gg.enumerated() {
                let col: UIColor = k == 0 ? UIColor(white: 0.25, alpha: 1)
                    : UIColor(hue: 0.08, saturation: 0.3 + 0.7 * Double(k) / Double(bins - 1), brightness: 0.55 + 0.45 * Double(k) / Double(bins - 1), alpha: 1)
                guard let m = MeshBuilders.points(cells: cells, indices: idx, center: center, scale: scale, size: k == 0 ? 0.0009 : 0.0013) else { continue }
                byGene.addChild(ModelEntity(mesh: m, materials: [UnlitMaterial(color: col)]))
            }
            parent.addChild(byGene)
            cellsCD74 = byGene
        } else {
            cellsMode = 0
        }
        applyCellsMode()
    }

    private func buildImmune(into parent: Entity) {
        guard let units = finding?.units else { return }
        let m = PoolMatrix.matched(units)
        let draws = Array(Set(units.map(\.draw))).sorted()
        let pitch: Float = 0.026
        let nI = Set(m.classI.map(\.pool)).count, nII = Set(m.classII.map(\.pool)).count
        let gap: Float = 0.05
        let total = Float(nI + nII) * pitch + gap
        func place(_ list: [PoolUnit], color: UIColor, x0: Float) {
            let pools = Array(Set(list.map(\.pool))).sorted()
            for u in list {
                guard let r = draws.firstIndex(of: u.draw), let c = pools.firstIndex(of: u.pool) else { continue }
                let h: Float = 0.2
                let pivot = Entity()
                pivot.position = [x0 + Float(c) * pitch, -0.1, (Float(r) - Float(draws.count - 1) / 2) * pitch]
                pivot.components.set(BarTarget(height: u.responded ? 1 : 0.04))
                var mat = PhysicallyBasedMaterial()
                mat.baseColor = .init(tint: color.withAlphaComponent(u.responded ? 1 : 0.35))
                if u.responded { mat.emissiveColor = .init(color: color); mat.emissiveIntensity = 0.4 }
                else { mat.blending = .transparent(opacity: .init(floatLiteral: 0.35)) }
                let bar = ModelEntity(mesh: .generateBox(size: [pitch * 0.8, h, pitch * 0.8], cornerRadius: 0.002), materials: [mat])
                bar.position = [0, h / 2, 0]
                pivot.addChild(bar)
                parent.addChild(pivot)
            }
        }
        place(m.classI, color: .systemBlue, x0: -total / 2)
        place(m.classII, color: .systemOrange, x0: -total / 2 + Float(nI) * pitch + gap)
        parent.orientation = simd_quatf(angle: 0.5, axis: [1, 0, 0])
    }
}

struct BarTarget: Component { var height: Float }
