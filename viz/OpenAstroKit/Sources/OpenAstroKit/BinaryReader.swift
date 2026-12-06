import Foundation

public enum DecodeError: Error, Equatable {
    case truncated(expected: Int, actual: Int)
    case badSidecar(String)
}

enum BinaryReader {
    static func floats(_ data: Data, at offset: Int, count: Int) throws -> [Float] {
        let need = offset + count * 4
        guard count >= 0, data.count >= need else { throw DecodeError.truncated(expected: need, actual: data.count) }
        return data.withUnsafeBytes { raw in
            (0..<count).map { Float(bitPattern: UInt32(littleEndian: raw.loadUnaligned(fromByteOffset: offset + $0 * 4, as: UInt32.self))) }
        }
    }

    static func uint32s(_ data: Data, at offset: Int, count: Int) throws -> [UInt32] {
        let need = offset + count * 4
        guard count >= 0, data.count >= need else { throw DecodeError.truncated(expected: need, actual: data.count) }
        return data.withUnsafeBytes { raw in
            (0..<count).map { UInt32(littleEndian: raw.loadUnaligned(fromByteOffset: offset + $0 * 4, as: UInt32.self)) }
        }
    }

    static func uint8s(_ data: Data, at offset: Int, count: Int) throws -> [UInt8] {
        let need = offset + count
        guard count >= 0, data.count >= need else { throw DecodeError.truncated(expected: need, actual: data.count) }
        return Array(data[data.startIndex + offset ..< data.startIndex + need])
    }

    static func sidecar(_ data: Data) throws -> [String: Any] {
        guard let obj = try? JSONSerialization.jsonObject(with: data) as? [String: Any] else {
            throw DecodeError.badSidecar("not a JSON object")
        }
        return obj
    }
}
