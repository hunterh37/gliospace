import Foundation
import simd

/// mesh_<date>_<label>.bin: float32 xyz (mm, scanner RAS), uint32 triangle indices, float32 scalar per vertex (NaN where undefined).
public struct ScanMesh: Sendable {
    public let label: String
    public let study: String
    public let positions: [Float]
    public let indices: [UInt32]
    public let scalars: [Float]
    public var vertexCount: Int { positions.count / 3 }
    public var triangleCount: Int { indices.count / 3 }

    public init(bin: Data, sidecar: Data) throws {
        let side = try BinaryReader.sidecar(sidecar)
        guard let nv = side["n_vertices"] as? Int else { throw DecodeError.badSidecar("n_vertices") }
        guard let nt = side["n_triangles"] as? Int else { throw DecodeError.badSidecar("n_triangles") }
        label = side["label"] as? String ?? ""
        study = side["study"] as? String ?? ""
        positions = try BinaryReader.floats(bin, at: 0, count: nv * 3)
        indices = try BinaryReader.uint32s(bin, at: nv * 12, count: nt * 3)
        scalars = try BinaryReader.floats(bin, at: nv * 12 + nt * 12, count: nv)
        if let bad = indices.first(where: { Int($0) >= nv }) {
            throw DecodeError.badSidecar("index \(bad) out of range")
        }
    }

    public var center: SIMD3<Float> {
        guard vertexCount > 0 else { return .zero }
        var lo = SIMD3<Float>(repeating: .infinity), hi = SIMD3<Float>(repeating: -.infinity)
        for i in 0..<vertexCount {
            let p = SIMD3<Float>(positions[i * 3], positions[i * 3 + 1], positions[i * 3 + 2])
            lo = pointwiseMin(lo, p); hi = pointwiseMax(hi, p)
        }
        return (lo + hi) / 2
    }

    /// Area-weighted smooth vertex normals, flat array xyz.
    public func vertexNormals() -> [Float] {
        var acc = [SIMD3<Float>](repeating: .zero, count: vertexCount)
        func p(_ i: UInt32) -> SIMD3<Float> {
            SIMD3(positions[Int(i) * 3], positions[Int(i) * 3 + 1], positions[Int(i) * 3 + 2])
        }
        for t in 0..<triangleCount {
            let a = indices[t * 3], b = indices[t * 3 + 1], c = indices[t * 3 + 2]
            let n = simd_cross(p(b) - p(a), p(c) - p(a))
            acc[Int(a)] += n; acc[Int(b)] += n; acc[Int(c)] += n
        }
        var out = [Float](); out.reserveCapacity(vertexCount * 3)
        for v in acc {
            let len = simd_length(v)
            let n = len > 0 ? v / len : SIMD3<Float>(0, 0, 1)
            out.append(contentsOf: [n.x, n.y, n.z])
        }
        return out
    }
}

public struct ScanFile: Hashable, Sendable {
    public let study: String
    public let label: String
    public let binURL: URL
    public var sidecarURL: URL { binURL.deletingPathExtension().appendingPathExtension("json") }
}

public enum ScanIndex {
    /// Parses `mesh_<date>_<label>.bin` names in a folder; returns studies sorted by date with their label files.
    public static func studies(in folder: URL) -> [(study: String, files: [String: ScanFile])] {
        let names = (try? FileManager.default.contentsOfDirectory(at: folder, includingPropertiesForKeys: nil)) ?? []
        var map: [String: [String: ScanFile]] = [:]
        for url in names where url.pathExtension == "bin" {
            guard let f = parse(url) else { continue }
            map[f.study, default: [:]][f.label] = f
        }
        return map.keys.sorted().map { ($0, map[$0]!) }
    }

    public static func parse(_ url: URL) -> ScanFile? {
        let stem = url.deletingPathExtension().lastPathComponent
        let parts = stem.split(separator: "_", maxSplits: 2).map(String.init)
        guard parts.count == 3, parts[0] == "mesh" else { return nil }
        return ScanFile(study: parts[1], label: parts[2], binURL: url)
    }
}
