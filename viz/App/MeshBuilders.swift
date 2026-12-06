import RealityKit
import OpenAstroKit
import UIKit

enum MeshBuilders {
    /// Tiny tetrahedra, one mesh per group of point indices.
    static func points(cells: Cells3D, indices: [Int], center: SIMD3<Float>, scale: Float, size: Float) -> MeshResource? {
        guard !indices.isEmpty else { return nil }
        var pos = [SIMD3<Float>](); pos.reserveCapacity(indices.count * 4)
        var idx = [UInt32](); idx.reserveCapacity(indices.count * 12)
        let s = size
        for i in indices {
            let c = (cells.position(i) - center) * scale
            let b = UInt32(pos.count)
            pos.append(c + SIMD3(s, s, s)); pos.append(c + SIMD3(s, -s, -s))
            pos.append(c + SIMD3(-s, s, -s)); pos.append(c + SIMD3(-s, -s, s))
            idx += [b, b + 1, b + 2, b, b + 3, b + 1, b, b + 2, b + 3, b + 1, b + 3, b + 2]
        }
        var d = MeshDescriptor(name: "points")
        d.positions = MeshBuffer(pos)
        d.primitives = .triangles(idx)
        return try? MeshResource.generate(from: [d])
    }

    static func scan(_ m: ScanMesh, center: SIMD3<Float>, scale: Float) -> MeshResource? {
        let n = m.vertexCount
        guard n > 0 else { return nil }
        let normals = m.vertexNormals()
        var pos = [SIMD3<Float>](), nor = [SIMD3<Float>]()
        for i in 0..<n {
            pos.append((SIMD3(m.positions[i * 3], m.positions[i * 3 + 1], m.positions[i * 3 + 2]) - center) * scale)
            nor.append(SIMD3(normals[i * 3], normals[i * 3 + 1], normals[i * 3 + 2]))
        }
        var d = MeshDescriptor(name: m.label)
        d.positions = MeshBuffer(pos)
        d.normals = MeshBuffer(nor)
        d.primitives = .triangles(m.indices)
        return try? MeshResource.generate(from: [d])
    }
}

extension UIColor {
    static func hsv(_ h: Double, _ s: Double = 0.7, _ v: Double = 0.95) -> UIColor {
        UIColor(hue: h, saturation: s, brightness: v, alpha: 1)
    }
}
