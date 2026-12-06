import Foundation
import simd

/// vol_<date>_<seq>.bin: uint8 voxels, x fastest then y then z. Sidecar JSON gives dims, spacing_mm, affine (voxel to scanner RAS mm), window.
public struct Volume: Sendable {
    public enum Axis: Int, Sendable { case sagittal = 0, coronal = 1, axial = 2 }

    public let study: String
    public let sequence: String
    public let dims: SIMD3<Int>
    public let spacingMM: SIMD3<Float>
    /// Row-major 4x4, voxel index to scanner RAS mm.
    public let affine: [Double]
    public let windowLow: Double
    public let windowHigh: Double
    public let voxels: [UInt8]

    public init(bin: Data, sidecar: Data) throws {
        let side = try BinaryReader.sidecar(sidecar)
        guard let d = side["dims"] as? [Int], d.count == 3, d.allSatisfy({ $0 > 0 }) else { throw DecodeError.badSidecar("dims") }
        guard let sp = side["spacing_mm"] as? [Double], sp.count == 3 else { throw DecodeError.badSidecar("spacing_mm") }
        guard let rows = side["affine"] as? [[Double]], rows.count == 4, rows.allSatisfy({ $0.count == 4 }) else {
            throw DecodeError.badSidecar("affine")
        }
        let win = side["window"] as? [String: Any]
        study = side["study"] as? String ?? ""
        sequence = side["sequence"] as? String ?? ""
        dims = SIMD3(d[0], d[1], d[2])
        spacingMM = SIMD3(Float(sp[0]), Float(sp[1]), Float(sp[2]))
        affine = rows.flatMap { $0 }
        windowLow = (win?["low"] as? Double) ?? 0
        windowHigh = (win?["high"] as? Double) ?? 0
        voxels = try BinaryReader.uint8s(bin, at: 0, count: d[0] * d[1] * d[2])
    }

    public func voxel(_ x: Int, _ y: Int, _ z: Int) -> UInt8 {
        voxels[(z * dims.y + y) * dims.x + x]
    }

    /// World (scanner RAS mm) position of a voxel index (may be fractional).
    public func world(_ i: SIMD3<Double>) -> SIMD3<Double> {
        let a = affine
        return SIMD3(a[0] * i.x + a[1] * i.y + a[2] * i.z + a[3],
                     a[4] * i.x + a[5] * i.y + a[6] * i.z + a[7],
                     a[8] * i.x + a[9] * i.y + a[10] * i.z + a[11])
    }

    public var worldCenter: SIMD3<Double> {
        world(SIMD3(Double(dims.x - 1) / 2, Double(dims.y - 1) / 2, Double(dims.z - 1) / 2))
    }

    /// Voxel axis (as `Axis.rawValue` 0=x, 1=y, 2=z) most aligned with an anatomical direction:
    /// sagittal = world x (left-right), coronal = world y (front-back), axial = world z (up-down).
    public func voxelAxis(anatomical a: Axis) -> Axis {
        let w = a.rawValue
        var best = 0
        for k in 1..<3 where abs(affine[w * 4 + k]) > abs(affine[w * 4 + best]) { best = k }
        return Axis(rawValue: best)!
    }

    public func sliceCount(_ axis: Axis) -> Int { dims[axis.rawValue] }

    /// Slice size (width, height) for an axis. Axial: x by y. Coronal: x by z. Sagittal: y by z.
    public func sliceSize(_ axis: Axis) -> (width: Int, height: Int) {
        switch axis {
        case .axial: return (dims.x, dims.y)
        case .coronal: return (dims.x, dims.z)
        case .sagittal: return (dims.y, dims.z)
        }
    }

    /// Row-major slice, width fastest.
    public func slice(_ axis: Axis, index: Int) -> [UInt8] {
        let i = min(max(index, 0), sliceCount(axis) - 1)
        let (w, h) = sliceSize(axis)
        var out = [UInt8](repeating: 0, count: w * h)
        for v in 0..<h {
            for u in 0..<w {
                switch axis {
                case .axial: out[v * w + u] = voxel(u, v, i)
                case .coronal: out[v * w + u] = voxel(u, i, v)
                case .sagittal: out[v * w + u] = voxel(i, u, v)
                }
            }
        }
        return out
    }
}

public struct VolumeFile: Hashable, Sendable {
    public let study: String
    public let sequence: String
    public let binURL: URL
    public var sidecarURL: URL { binURL.deletingPathExtension().appendingPathExtension("json") }
}

public enum VolumeIndex {
    /// Parses `vol_<date>_<seq>.bin` names; returns dates sorted ascending with their sequence files.
    public static func studies(in folder: URL) -> [(study: String, files: [String: VolumeFile])] {
        let urls = (try? FileManager.default.contentsOfDirectory(at: folder, includingPropertiesForKeys: nil)) ?? []
        var map: [String: [String: VolumeFile]] = [:]
        for url in urls where url.pathExtension == "bin" {
            guard let f = parse(url) else { continue }
            map[f.study, default: [:]][f.sequence] = f
        }
        return map.keys.sorted().map { ($0, map[$0]!) }
    }

    public static func parse(_ url: URL) -> VolumeFile? {
        let parts = url.deletingPathExtension().lastPathComponent.split(separator: "_", maxSplits: 2).map(String.init)
        guard parts.count == 3, parts[0] == "vol" else { return nil }
        return VolumeFile(study: parts[1], sequence: parts[2], binURL: url)
    }
}
