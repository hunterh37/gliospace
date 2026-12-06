import Foundation
import simd

/// cells.bin: float32 xyz [n,3] then uint8 state index [n]. Sidecar gives n_cells and states.
public struct Cells3D: Sendable {
    public let count: Int
    public let states: [String]
    public let xyz: [Float]
    public let state: [UInt8]
    public let minXYZ: SIMD3<Float>
    public let maxXYZ: SIMD3<Float>

    public init(bin: Data, sidecar: Data) throws {
        let side = try BinaryReader.sidecar(sidecar)
        guard let n = side["n_cells"] as? Int else { throw DecodeError.badSidecar("n_cells") }
        guard let states = side["states"] as? [String] else { throw DecodeError.badSidecar("states") }
        self.count = n
        self.states = states
        self.xyz = try BinaryReader.floats(bin, at: 0, count: n * 3)
        self.state = try BinaryReader.uint8s(bin, at: n * 12, count: n)
        var lo = SIMD3<Float>(repeating: .infinity), hi = SIMD3<Float>(repeating: -.infinity)
        for i in 0..<n {
            let p = SIMD3<Float>(xyz[i * 3], xyz[i * 3 + 1], xyz[i * 3 + 2])
            lo = pointwiseMin(lo, p); hi = pointwiseMax(hi, p)
        }
        if n == 0 { lo = .zero; hi = .zero }
        minXYZ = lo; maxXYZ = hi
    }

    public func position(_ i: Int) -> SIMD3<Float> {
        SIMD3(xyz[i * 3], xyz[i * 3 + 1], xyz[i * 3 + 2])
    }

    public func stateName(_ i: Int) -> String {
        let s = Int(state[i])
        return s < states.count ? states[s] : "Unknown"
    }
}

/// genes/<GENE>.bin: float32 expression per cell. Sidecar gives n_cells, unit, min, max.
public struct GeneExpression: Sendable {
    public let values: [Float]
    public let unit: String
    public let minValue: Float
    public let maxValue: Float

    public init(bin: Data, sidecar: Data, expectedCells: Int? = nil) throws {
        let side = try BinaryReader.sidecar(sidecar)
        guard let n = side["n_cells"] as? Int else { throw DecodeError.badSidecar("n_cells") }
        if let e = expectedCells, e != n { throw DecodeError.badSidecar("n_cells \(n) != \(e)") }
        values = try BinaryReader.floats(bin, at: 0, count: n)
        unit = side["unit"] as? String ?? ""
        minValue = (side["min"] as? Double).map(Float.init) ?? values.min() ?? 0
        maxValue = (side["max"] as? Double).map(Float.init) ?? values.max() ?? 0
    }

    /// Bin index 0...bins-1 for a value, 0 meaning undetected (value <= 0).
    public func bin(_ i: Int, bins: Int) -> Int {
        let v = values[i]
        guard v > 0, maxValue > 0 else { return 0 }
        return min(bins - 1, 1 + Int(v / maxValue * Float(bins - 1)))
    }
}
