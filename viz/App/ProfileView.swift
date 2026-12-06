import SwiftUI
import UniformTypeIdentifiers
import OpenAstroKit

/// Public case facts, bundled as case.json (research/seed/case.public.json origin).
struct PublicCase: Decodable {
    struct Info: Decodable {
        struct CN: Decodable { let gain: [String]?; let loss: [String]? }
        let diagnosis: String
        let drivers: [String]
        let absent: [String]
        let copy_number: CN?
    }
    struct Hyp: Decodable { let id: String; let title: String }
    let `case`: Info
    let hypotheses: [Hyp]?

    static func load() -> PublicCase? {
        guard let u = Bundle.main.url(forResource: "case", withExtension: "json"),
              let d = try? Data(contentsOf: u) else { return nil }
        return try? JSONDecoder().decode(PublicCase.self, from: d)
    }
}

struct ProfileView: View {
    @Environment(ExportStore.self) private var store
    @State private var pub = PublicCase.load()
    @State private var timeline: [TimelineEntry] = []
    @State private var importing = false

    static let treatmentCategories: Set<String> = ["treatment", "medication", "surgery", "vaccine", "treatment hold", "treatment decision", "planned"]

    var body: some View {
        ScrollView {
            VStack(alignment: .leading, spacing: 16) {
                if let c = pub?.case {
                    section("Diagnosis") { Text(c.diagnosis) }
                    section("Drivers") { ForEach(c.drivers, id: \.self) { Text($0) } }
                    section("Absent markers") { Text(c.absent.joined(separator: ", ")) }
                    if let cn = c.copy_number {
                        section("Copy number") {
                            if let g = cn.gain, !g.isEmpty { Text("Gain: " + g.joined(separator: ", ")) }
                            if let l = cn.loss, !l.isEmpty { Text("Loss: " + l.joined(separator: ", ")) }
                        }
                    }
                } else {
                    Text("case.json unavailable").foregroundStyle(.secondary)
                }
                section("Gate") {
                    let rows = store.loadGate().filter { $0.tier != "lead" }
                    ForEach(rows) { g in Text("\(g.id) \(g.tier): \(g.title)") }
                    Text("Findings: \(store.loadGate().filter { $0.tier == "finding" }.count)")
                }
                section("Treatment timeline") {
                    if timeline.isEmpty {
                        Text("No timeline imported.").foregroundStyle(.secondary)
                    }
                    Button("Import timeline CSV") { importing = true }
                    ForEach(timeline.filter { Self.treatmentCategories.contains($0.category) }) { e in
                        VStack(alignment: .leading, spacing: 2) {
                            Text(e.event)
                            Text(e.date + (e.endDate.map { " to \($0)" } ?? "") + ", " + e.category)
                                .font(.caption).foregroundStyle(.secondary)
                        }
                    }
                }
            }
            .frame(maxWidth: .infinity, alignment: .leading)
            .padding(.horizontal, 4)
        }
        .task(id: store.revision) { timeline = store.loadTimeline() }
        .fileImporter(isPresented: $importing, allowedContentTypes: [.commaSeparatedText, .plainText]) { result in
            if case .success(let url) = result { store.importTimeline(url) }
        }
    }

    private func section<C: View>(_ title: String, @ViewBuilder _ content: () -> C) -> some View {
        VStack(alignment: .leading, spacing: 4) {
            Text(title).font(.headline)
            content()
        }
    }
}
