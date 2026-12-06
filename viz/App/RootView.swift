import SwiftUI
import UniformTypeIdentifiers

enum SceneKind: String, CaseIterable, Identifiable {
    case story = "Story", profile = "Profile", brain = "Brain", cells = "Cells", scan = "Scan", finding = "Finding"
    var id: String { rawValue }
}

struct RootView: View {
    @Environment(ExportStore.self) private var store
    @AppStorage("noticeAccepted") private var noticeAccepted = false
    @State private var scene: SceneKind = .story
    @State private var importing = false

    var body: some View {
        VStack(spacing: 8) {
            HStack {
                Text("OpenAstro").font(.title2.bold())
                Spacer()
                Button("Import exports") { importing = true }
            }
            Picker("Scene", selection: $scene) {
                ForEach(SceneKind.allCases) { Text($0.rawValue).tag($0) }
            }
            .pickerStyle(.segmented)
            if let e = store.importError {
                Text(e).font(.footnote).foregroundStyle(.red)
            }
            Group {
                switch scene {
                case .story: StoryView()
                case .profile: ProfileView()
                case .brain: BrainView()
                case .cells: CellsSceneView()
                case .scan: ScanSceneView()
                case .finding: FindingSceneView()
                }
            }
            .id(store.revision)
        }
        .padding()
        .fileImporter(isPresented: $importing, allowedContentTypes: [.folder]) { result in
            if case .success(let url) = result { store.importFolder(url) }
        }
        .sheet(isPresented: .constant(!noticeAccepted)) {
            NoticeView { noticeAccepted = true }.interactiveDismissDisabled()
        }
    }
}

struct NoticeView: View {
    let accept: () -> Void
    var body: some View {
        VStack(spacing: 16) {
            Text("Research use only").font(.title.bold())
            Text("OpenAstro displays exported research data. It gives no medical advice and makes no diagnosis or treatment claim. Data stays on this device and is excluded from backup.")
            Button("Continue", action: accept).buttonStyle(.borderedProminent)
        }
        .padding(32)
    }
}

struct MissingDataView: View {
    let what: String
    var body: some View {
        ContentUnavailableView("No \(what) data", systemImage: "folder",
                               description: Text("Use Import exports and choose the exports folder."))
    }
}
