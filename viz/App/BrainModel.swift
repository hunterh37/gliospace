import SwiftUI
import RealityKit
import OpenAstroKit

/// Shared state for the Brain scene. The window, the volumetric window and the immersive space each clone `template`.
@Observable
@MainActor
final class BrainModel {
    static let sequences = ["flair", "t1post", "adc"]
    static let sequenceNames = ["flair": "FLAIR", "t1post": "T1post", "adc": "ADC"]

    var studies: [(study: String, files: [String: VolumeFile])] = []
    var index = 0
    var sequence = "flair"
    var level: Double = 30
    var cutAxis: Volume.Axis = .axial
    var cutFraction: Double = 1
    var showMesh = true
    var meshAvailable = false
    var volume: Volume?
    var template = Entity()
    var revision = 0
    var yaw: Float = 0
    var zoom: Float = 1
    var baseYaw: Float = 0
    var baseZoom: Float = 1
    var message: String?
    private var generation = 0
    private var loadedRevision = -1

    var date: String { studies.indices.contains(index) ? studies[index].study : "" }
    var availableSequences: [String] {
        studies.indices.contains(index) ? Self.sequences.filter { studies[index].files[$0] != nil } : []
    }

    func loadIfNeeded(_ store: ExportStore) async {
        guard loadedRevision != store.revision else { return }
        loadedRevision = store.revision
        let keep = date
        studies = store.volumeStudies()
        if let i = studies.firstIndex(where: { $0.study == keep }) { index = i } else { index = max(0, studies.count - 1) }
        await rebuild(store)
    }

    func rebuild(_ store: ExportStore) async {
        generation += 1
        let gen = generation
        guard studies.indices.contains(index) else {
            volume = nil; template = Entity(); revision += 1; return
        }
        let files = studies[index].files
        guard let f = files[sequence] ?? Self.sequences.compactMap({ files[$0] }).first else {
            volume = nil; template = Entity(); revision += 1; return
        }
        do {
            let v = try store.loadVolume(f)
            let flair = store.flairMesh(for: studies[index].study)
            meshAvailable = flair != nil
            let mesh = showMesh ? flair : nil
            let e = await BrainBuilder.build(volume: v, mesh: mesh, level: level, cutAxis: cutAxis, cutFraction: cutFraction)
            guard gen == generation else { return }
            volume = v; template = e; message = nil; revision += 1
        } catch {
            message = error.localizedDescription
        }
    }
}

/// RAS mm (x right, y anterior, z superior) to RealityKit meters at 1:1, viewer facing the patient's front.
private func rk(_ p: SIMD3<Double>, _ c: SIMD3<Double>) -> SIMD3<Float> {
    let d = (p - c) * 0.001
    return SIMD3(Float(-d.x), Float(d.z), Float(d.y))
}

enum BrainBuilder {
    @MainActor
    static func build(volume v: Volume, mesh: ScanMesh?, level: Double, cutAxis: Volume.Axis, cutFraction: Double) async -> Entity {
        let root = Entity()
        let n = [v.dims.x, v.dims.y, v.dims.z]
        let s = v.voxelAxis(anatomical: .axial).rawValue
        let others = [0, 1, 2].filter { $0 != s }
        let o0 = others[0], o1 = others[1]
        let cv = v.voxelAxis(anatomical: cutAxis).rawValue
        let cutIdx = Int((cutFraction * Double(n[cv])).rounded())
        let lo = level, hi = min(255, level + 100)
        let w = n[o0], h = n[o1]
        let stride = n[s] > 96 ? 2 : 1
        let center = v.worldCenter
        var lut = [UInt8](repeating: 0, count: 256)
        var lutA = [UInt8](repeating: 0, count: 256)
        for i in 0..<256 {
            let t = min(1, max(0, (Double(i) - lo) / max(1, hi - lo)))
            let a = t * 0.55
            lut[i] = UInt8(t * a * 255)
            lutA[i] = UInt8(a * 255)
        }
        for i in Swift.stride(from: 0, to: n[s], by: stride) {
            if cv == s && i >= cutIdx { continue }
            var rgba = [UInt8](repeating: 0, count: w * h * 4)
            var c = [0, 0, 0]
            c[s] = i
            var any = false
            for b in 0..<h {
                c[o1] = b
                for a in 0..<w {
                    c[o0] = a
                    if c[cv] >= cutIdx { continue }
                    let val = Int(v.voxels[(c[2] * v.dims.y + c[1]) * v.dims.x + c[0]])
                    let o = (b * w + a) * 4
                    let g = lut[val]
                    rgba[o] = g; rgba[o + 1] = g; rgba[o + 2] = g; rgba[o + 3] = lutA[val]
                    if lutA[val] > 0 { any = true }
                }
            }
            guard any, let cg = cgImage(rgba, w, h),
                  let tex = try? await TextureResource(image: cg, options: .init(semantic: .color)) else { continue }
            func corner(_ a: Int, _ b: Int) -> SIMD3<Float> {
                var cc = [Double(0), 0, 0]
                cc[s] = Double(i); cc[o0] = Double(a); cc[o1] = Double(b)
                return rk(v.world(SIMD3(cc[0], cc[1], cc[2])), center)
            }
            var d = MeshDescriptor(name: "plane")
            d.positions = MeshBuffer([corner(0, 0), corner(w - 1, 0), corner(w - 1, h - 1), corner(0, h - 1)])
            d.textureCoordinates = MeshBuffer([SIMD2<Float>(0, 0), SIMD2(1, 0), SIMD2(1, 1), SIMD2(0, 1)])
            d.primitives = .triangles([0, 1, 2, 0, 2, 3])
            guard let mr = try? MeshResource.generate(from: [d]) else { continue }
            var m = UnlitMaterial()
            m.color = .init(tint: .white, texture: .init(tex))
            m.blending = .transparent(opacity: .init(floatLiteral: 1.0))
            m.faceCulling = .none
            root.addChild(ModelEntity(mesh: mr, materials: [m]))
        }
        if let sm = mesh, sm.vertexCount > 0 {
            let nor = sm.vertexNormals()
            var pos = [SIMD3<Float>](), nn = [SIMD3<Float>]()
            for k in 0..<sm.vertexCount {
                pos.append(rk(SIMD3(Double(sm.positions[k * 3]), Double(sm.positions[k * 3 + 1]), Double(sm.positions[k * 3 + 2])), center))
                nn.append(SIMD3(-nor[k * 3], nor[k * 3 + 2], nor[k * 3 + 1]))
            }
            var d = MeshDescriptor(name: "flair")
            d.positions = MeshBuffer(pos)
            d.normals = MeshBuffer(nn)
            d.primitives = .triangles(sm.indices)
            if let mr = try? MeshResource.generate(from: [d]) {
                var m = PhysicallyBasedMaterial()
                m.baseColor = .init(tint: UIColor.systemOrange.withAlphaComponent(0.8))
                m.blending = .transparent(opacity: .init(floatLiteral: 0.8))
                m.roughness = 0.6
                root.addChild(ModelEntity(mesh: mr, materials: [m]))
            }
        }
        return root
    }

    static func cgImage(_ rgba: [UInt8], _ w: Int, _ h: Int) -> CGImage? {
        guard let p = CGDataProvider(data: Data(rgba) as CFData) else { return nil }
        return CGImage(width: w, height: h, bitsPerComponent: 8, bitsPerPixel: 32, bytesPerRow: w * 4,
                       space: CGColorSpaceCreateDeviceRGB(),
                       bitmapInfo: CGBitmapInfo(rawValue: CGImageAlphaInfo.premultipliedLast.rawValue),
                       provider: p, decode: nil, shouldInterpolate: true, intent: .defaultIntent)
    }

    static func grayImage(_ px: [UInt8], _ w: Int, _ h: Int) -> CGImage? {
        guard let p = CGDataProvider(data: Data(px) as CFData) else { return nil }
        return CGImage(width: w, height: h, bitsPerComponent: 8, bitsPerPixel: 8, bytesPerRow: w,
                       space: CGColorSpaceCreateDeviceGray(), bitmapInfo: CGBitmapInfo(rawValue: 0),
                       provider: p, decode: nil, shouldInterpolate: true, intent: .defaultIntent)
    }
}
