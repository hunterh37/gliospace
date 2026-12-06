import SwiftUI
import RealityKit
import OpenAstroKit

struct FindingSceneView: View {
    @Environment(ExportStore.self) private var store
    @State private var data: (units: [PoolUnit], result: FindingResult)?
    @State private var root = Entity()

    static let tier = "candidate"
    // Kill criterion as preregistered, from `harness/ledger.py show H019`.
    static let killCriterion = "Difference <10 percentage points at pool level, or direction reverses in single-peptide pools, or class II responses disappear when scored CD4-only."

    var body: some View {
        if !store.has("H019") {
            MissingDataView(what: "finding")
        } else {
            VStack(spacing: 6) {
                viewer
                if let r = data?.result.main { panel(r) }
            }
            .task { data = try? store.loadFinding(); build() }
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

    private func panel(_ r: FindingResult.Main) -> some View {
        VStack(alignment: .leading, spacing: 4) {
            Text("H019 pool x draw").font(.headline)
            Text("Tier \(Self.tier)")
            Text(String(format: "Effect %.1f pp (95%% CI %.0f to %.0f)", r.diffPP, r.diffCILoPP, r.diffCIHiPP))
            Text(String(format: "Fisher p=%.4f", r.fisherP))
            Text("Class II CD4 \(r.kClassIICD4)/\(r.nClassIICD4), class I CD8 \(r.kClassICD8)/\(r.nClassICD8)")
            Text("Kill criterion: \(Self.killCriterion)").font(.footnote)
            Text("Source: research/out/H019/H019_results.json, research/analyses/H019_pool_level_cd4_cd8.py")
                .font(.caption2).foregroundStyle(.secondary)
            HStack(spacing: 12) {
                Label("Class I CD8", systemImage: "square.fill").foregroundStyle(.blue)
                Label("Class II CD4", systemImage: "square.fill").foregroundStyle(.orange)
            }.font(.caption)
        }
        .frame(maxWidth: .infinity, alignment: .leading)
        .padding(10)
        .background(.regularMaterial, in: RoundedRectangle(cornerRadius: 12))
    }

    /// One bar per pool x draw unit. Rows are draws, columns are pools. Height 1 = response, flat = none.
    private func build() {
        guard let units = data?.units else { return }
        root.children.removeAll()
        let m = PoolMatrix.matched(units)
        let draws = Array(Set(units.map(\.draw))).sorted()
        let pitch: Float = 0.03
        func place(_ list: [PoolUnit], color: UIColor, xOffset: Float) {
            let pools = Array(Set(list.map(\.pool))).sorted()
            for u in list {
                guard let r = draws.firstIndex(of: u.draw), let c = pools.firstIndex(of: u.pool) else { continue }
                let h: Float = u.responded ? 0.25 : 0.01
                let mesh = MeshResource.generateBox(size: [pitch * 0.8, h, pitch * 0.8])
                let e = ModelEntity(mesh: mesh, materials: [SimpleMaterial(color: color.withAlphaComponent(u.responded ? 1 : 0.4), isMetallic: false)])
                e.position = [xOffset + Float(c) * pitch, h / 2, (Float(r) - Float(draws.count - 1) / 2) * pitch]
                root.addChild(e)
            }
        }
        let nI = Set(m.classI.map(\.pool)).count, nII = Set(m.classII.map(\.pool)).count
        let gap: Float = 0.06
        let total = Float(nI + nII) * pitch + gap
        place(m.classI, color: .systemBlue, xOffset: -total / 2)
        place(m.classII, color: .systemOrange, xOffset: -total / 2 + Float(nI) * pitch + gap)
        root.position = [0, -0.1, 0]
    }
}
