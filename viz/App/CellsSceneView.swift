import SwiftUI
import RealityKit
import OpenAstroKit

struct CellsSceneView: View {
    @Environment(ExportStore.self) private var store
    @State private var cells: Cells3D?
    @State private var gene = ""
    @State private var query = ""
    @State private var root = Entity()
    @State private var legend: [(String, UIColor)] = []
    private let geneBins = 8

    var body: some View {
        if !store.has("H002") {
            MissingDataView(what: "cell")
        } else {
            VStack(spacing: 6) {
                HStack {
                    TextField("Gene", text: $query).textFieldStyle(.roundedBorder)
                        .autocorrectionDisabled()
                        #if os(iOS)
                        .textInputAutocapitalization(.characters)
                        #endif
                        .onSubmit(applyGene)
                    Button("Color by state") { gene = ""; query = ""; rebuild() }
                }
                viewer
                ScrollView(.horizontal) {
                    HStack { ForEach(Array(legend.enumerated()), id: \.offset) { _, l in
                        HStack(spacing: 4) { Circle().fill(Color(l.1)).frame(width: 8, height: 8); Text(l.0).font(.caption2) }
                    } }
                }
            }
            .task { load() }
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

    private func load() {
        cells = try? store.loadCells()
        rebuild()
    }

    private func applyGene() {
        let g = query.uppercased()
        if store.geneNames().contains(g) { gene = g; rebuild() }
        else { store.importError = "Gene \(g) not in export." }
    }

    private func rebuild() {
        guard let cells else { return }
        root.children.removeAll()
        let ext = max(cells.maxXYZ.x - cells.minXYZ.x, cells.maxXYZ.y - cells.minXYZ.y, cells.maxXYZ.z - cells.minXYZ.z)
        let scale: Float = 0.6 / max(ext, 1e-6)
        let center = (cells.minXYZ + cells.maxXYZ) / 2
        var groups: [[Int]]
        var colors: [UIColor]
        var names: [String]
        if gene.isEmpty {
            groups = Array(repeating: [], count: cells.states.count)
            for i in 0..<cells.count { groups[min(Int(cells.state[i]), groups.count - 1)].append(i) }
            colors = cells.states.indices.map { .hsv(Double($0) / Double(cells.states.count)) }
            names = cells.states
        } else if let g = try? store.loadGene(gene, cells: cells.count) {
            groups = Array(repeating: [], count: geneBins)
            for i in 0..<cells.count { groups[g.bin(i, bins: geneBins)].append(i) }
            colors = (0..<geneBins).map { $0 == 0 ? UIColor(white: 0.35, alpha: 1) : .hsv(0.62 - 0.62 * Double($0) / Double(geneBins - 1), 0.85) }
            names = (0..<geneBins).map { $0 == 0 ? "\(gene) 0" : String(format: "%.1f", g.maxValue * Float($0 - 1) / Float(geneBins - 1)) }
        } else { return }
        legend = Array(zip(names, colors))
        for (k, idxs) in groups.enumerated() {
            guard let mesh = MeshBuilders.points(cells: cells, indices: idxs, center: center, scale: scale, size: 0.0018) else { continue }
            root.addChild(ModelEntity(mesh: mesh, materials: [UnlitMaterial(color: colors[k])]))
        }
    }
}
