#include "testkit.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <sstream>
#include <string>
#include <vector>

namespace {

// Two rectangular pulses on separate inlets, a single mixing junction and one
// shared outlet reach. Pure advection keeps the independent advective reference
// exact apart from the finite-volume discretization.
drain::Scenario confluence(double dispersion) {
    return check::parse("drainage 1\n"
        "run 0.5 0.4 800000\n"
        "node alpha inlet\n"
        "node bravo inlet\n"
        "node join junction\n"
        "node out outlet\n"
        "reach armA alpha join 80 20 1 " + std::to_string(dispersion) + "\n"
        "reach armB bravo join 60 20 1 " + std::to_string(dispersion) + "\n"
        "reach main join out 60 30 1 " + std::to_string(dispersion) + "\n"
        "site gate main 15 0.75\n"
        "source red\n"
        "source blue\n"
        "phase 5\n"
        "flow armA 1\nflow armB 1\nflow main 2\n"
        "supply alpha 1.2 red\n"
        "supply bravo 1.2 blue\n"
        "end\n"
        "phase 10\n"
        "flow armA 1\nflow armB 1\nflow main 2\n"
        "supply alpha 0\n"
        "supply bravo 0\n"
        "end\n"
        "phase 75\n"
        "flow armA 1\nflow armB 1\nflow main 2\n"
        "supply alpha 0\n"
        "supply bravo 0\n"
        "end\n");
}

const drain::LabelLedger* find_ledger(const drain::LabeledResult& r, const std::string& name) {
    for (const auto& ledger : r.ledgers) {
        if (ledger.name == name) {
            return &ledger;
        }
    }
    return nullptr;
}

double outlet_mass(const drain::LabelLedger& ledger) {
    double total = 0;
    for (const auto& receipt : ledger.receipts) {
        total += receipt.received.back();
    }
    return total;
}

// Independent pure-advection reference: each inlet injects Q*C*T mass and, once
// every parcel has flushed past the single outlet, that exact mass must arrive.
void advection_reference_mass() {
    const auto s = confluence(0.0);
    const auto r = drain::rehearse_labeled(s);
    const double injected_red = 1.0 * 1.2 * 5.0;
    const double injected_blue = 1.0 * 1.2 * 5.0;
    const auto* red = find_ledger(r, "red");
    const auto* blue = find_ledger(r, "blue");
    check::truth(red != nullptr && blue != nullptr, "both sources keep a ledger");
    const double red_out = outlet_mass(*red);
    const double blue_out = outlet_mass(*blue);
    check::truth(std::abs(red_out - injected_red) < 0.01 * injected_red,
                 "red outlet mass within 1% of its independent advective load");
    check::truth(std::abs(blue_out - injected_blue) < 0.01 * injected_blue,
                 "blue outlet mass within 1% of its independent advective load");
    // The two shares describe the same single joint receipt, not separate runs.
    const double joint_outlet = [&] {
        double total = 0;
        for (const auto& node : r.total.totals) {
            total += node.received;
        }
        return total;
    }();
    check::close(red_out + blue_out, joint_outlet, 1e-12,
                 "source shares add to the same outlet receipt");
    check::close(r.total.balance.received, injected_red + injected_blue,
                 0.01 * (injected_red + injected_blue), "joint receipt matches total load");
}

void overlap_window_is_queryable() {
    const auto s = confluence(0.001);
    const auto r = drain::rehearse_labeled(s);
    check::truth(r.overlaps.size() == 1, "one joint threshold-crossing window reported");
    const auto& window = r.overlaps.front();
    check::truth(window.site == 0, "overlap attached to the gate site");
    check::truth(window.end > window.start, "overlap spans a real interval");
    check::truth(window.peak_total >= 0.75, "joint peak crosses the total threshold");
    const auto* red = find_ledger(r, "red");
    const auto* blue = find_ledger(r, "blue");
    const double red_peak = red->series[0].maximum;
    const double blue_peak = blue->series[0].maximum;
    check::truth(red_peak < 0.75 && blue_peak < 0.75,
                 "neither source alone reaches the threshold");
    check::close(window.peak_shares[0] + window.peak_shares[1], window.peak_total, 1e-12,
                 "peak shares reconcile with the joint peak");
    // Every sample on the shared calendar carries both source shares and a total.
    for (const auto& ledger : r.ledgers) {
        if (ledger.label == static_cast<drain::Index>(-1)) {
            continue;
        }
        check::truth(ledger.series[0].readings.size()
                         == r.total.series[0].readings.size(),
                     "sources share the observation calendar");
    }
}

// Across diffusion, every source keeps a bookkeeping identity at the level of
// the total injected mass, and the joint identity closes to one part in 1e9.
void conservation_to_part_per_billion() {
    const auto s = confluence(0.004);
    const auto r = drain::rehearse_labeled(s);
    double injected = 0;
    for (const auto& info : r.labels) {
        injected += info.injected;
        const auto* ledger = find_ledger(r, info.name);
        const double load = ledger->closure.initial + ledger->closure.supplied;
        check::truth(std::abs(ledger->closure.error) <= 1e-9 * std::max(1.0, load),
                     "per-source conservation within one part per billion");
        check::truth(ledger->closure.stored >= 0 && ledger->closure.received >= 0,
                     "source stock and receipt are nonnegative");
    }
    const auto& b = r.total.balance;
    const double residual = std::abs(b.error);
    check::truth(residual <= 1e-9 * std::max(1.0, injected),
                 "joint inventory plus outlet conserves the total load within 1 ppb");
    check::close(b.initial + b.supplied, injected, 1e-12, "declared load fully registered");
    double per_reach = 0;
    for (double stored : r.total.inventory) {
        check::truth(stored >= 0, "joint reach inventory nonnegative");
        per_reach += stored;
    }
    check::close(per_reach, b.stored, 1e-12, "per-reach inventories sum to the joint store");
}

// Branching fixture with a stop and a later reopening: shares must never go
// negative through the diversion, stagnation and restart.
drain::Scenario branching() {
    return check::parse(R"(drainage 1
run 0.5 0.4 600000
node feed inlet
node side inlet
node fork junction
node north outlet
node south outlet
reach trunk feed fork 60 12 1 0.002
reach feeder side fork 48 12 1 0.002
reach high fork north 60 12 1 0.002
reach low fork south 60 12 1 0.002
site probe high 6 0.4
source first
source second
phase 6
flow trunk 1
flow feeder 1
flow high 1
flow low 1
supply feed 1.0 first
supply side 0.8 second
end
phase 14
flow trunk 1
flow feeder 1
flow high 0
flow low 2
supply feed 0.6 first
supply side 0.5 second
end
phase 40
flow trunk 1
flow feeder 1
flow high 1.4
flow low 0.6
supply feed 0
supply side 0
end
)");
}

void diversion_stop_and_reopen() {
    const auto s = branching();
    const auto r = drain::rehearse_labeled(s);
    for (const auto& ledger : r.ledgers) {
        for (double stored : ledger.inventory) {
            check::truth(stored >= -1e-12, "no negative source inventory after stop or reopen");
        }
        for (const auto& series : ledger.series) {
            for (const auto& reading : series.readings) {
                check::truth(reading.value >= 0, "no negative source share at a site");
            }
        }
        for (const auto& receipt : ledger.receipts) {
            double previous = 0;
            for (double value : receipt.received) {
                check::truth(value >= previous - 1e-12, "source receipts stay monotonic");
                previous = value;
            }
        }
    }
    // The stagnant high branch keeps its source mass during the stopped phase.
    const auto stop_phase = r.total.phases[1];
    check::truth(stop_phase.end == 14, "stop phase boundary retained");
    for (const auto& ledger : r.ledgers) {
        const auto before = ledger.receipts.empty() ? 0 : ledger.receipts[0].received[0];
        const auto after = ledger.receipts.empty() ? 0 : ledger.receipts[0].received[1];
        check::close(after, before, 1e-12, "closed branch emits no source mass while stopped");
    }
    // After reopening both sources reach the north outlet.
    for (const std::string name : {"first", "second"}) {
        const auto* ledger = find_ledger(r, name);
        check::truth(outlet_mass(*ledger) > 0, name + " delivers mass after the branch reopens");
    }
    const double injected = std::accumulate(r.labels.begin(), r.labels.end(), 0.0,
        [](double sum, const drain::LabelInfo& info) { return sum + info.injected; });
    check::truth(std::abs(r.total.balance.error) <= 1e-9 * std::max(1.0, injected),
                 "branching fixture closes through stop and restart");
}

void labeled_initial_mass() {
    auto s = confluence(0.002);
    // A labeled patch seed on the shared reach belongs to the red source.
    s.initial.push_back({2, drain::Shape::patch, 0.9, 2.0, 6.0, 0});
    drain::seal_network(s);
    const auto r = drain::rehearse_labeled(s);
    const auto* red = find_ledger(r, "red");
    const auto& main_reach = s.reaches[2];
    const double seeded = 0.9 * (6.0 - 2.0) * main_reach.area;
    check::close(red->closure.initial, seeded, 1e-10, "labeled initial mass assigned to its source");
    check::truth(std::abs(r.total.balance.error) <= 1e-9 * std::max(1.0, seeded + 12.0),
                 "seeded source still reconciles with the joint total");
}

void legacy_inputs_keep_total_basis() {
    // No source declarations: the legacy single-field route and report apply.
    auto s = check::parse(R"(drainage 1
run 0.5 0.4 200000
node feed inlet
node fork junction
node a outlet
node b outlet
reach head feed fork 40 8 1 0.002
reach left fork a 40 8 1 0.002
reach right fork b 40 8 1 0.002
phase 4
flow head 2
flow left 1
flow right 1
supply feed 1.5
end
phase 20
flow head 2
flow left 1
flow right 1
supply feed 0
end
)");
    check::truth(!drain::is_labeled(s), "unlabeled scenario stays on the total basis");
    const auto result = drain::rehearse(s);
    const auto report = check::report(s, result);
    check::truth(report.find("SOURCES,") == std::string::npos, "no source sections without labels");
    check::truth(report.find("drainage-report,1") != std::string::npos, "legacy report unchanged");

    // Labeled and unlabeled inputs may coexist; the unlabeled part is the bulk.
    auto mixed = s;
    mixed.sources = {"tagged"};
    mixed.phases[0].source_label.assign(mixed.nodes.size(), static_cast<drain::Index>(-1));
    mixed.phases[0].source_label[0] = 0;
    drain::seal_network(mixed);
    const auto r = drain::rehearse_labeled(mixed);
    check::truth(find_ledger(r, "bulk") != nullptr, "unlabeled input is reported as bulk");
    check::truth(find_ledger(r, "tagged") != nullptr, "labeled input keeps its source");
}

void grammar_rejects_bad_labels() {
    const std::string base = R"(drainage 1
run 0.5 0.4 200000
node a inlet
node j junction
node o outlet
reach r1 a j 20 8 1 0
reach r2 j o 20 8 1 0
source red
phase 4
flow r1 1
flow r2 1
supply a 1 red
end
phase 12
flow r1 1
flow r2 1
supply a 0
end
)";
    check::truth(drain::is_labeled(check::parse(base)), "labeled grammar parses");
    const std::vector<std::pair<std::string, std::string>> edits{
        {"supply a 1 red", "supply a 1 ghost"},
        {"source red", "source red\nsource red"},
        {"source red", "source bulk"},
        {"source red", ""},
    };
    for (const auto& edit : edits) {
        auto text = base;
        const auto at = text.find(edit.first);
        check::truth(at != std::string::npos, "fixture contains edited text");
        text.replace(at, edit.first.size(), edit.second);
        check::raises<drain::ConfigError>([&] { check::parse(text); }, "");
    }
    // A source label out of range injected directly is caught at sealing.
    auto s = check::parse(base);
    s.phases[0].source_label[0] = 7;
    check::raises<drain::ConfigError>([&] { drain::seal_network(s); }, "undeclared tracer source");
}

void report_exposes_joint_attribution() {
    const auto s = confluence(0.001);
    const auto r = drain::rehearse_labeled(s);
    std::ostringstream out;
    drain::write_labeled_report(out, s, r);
    const auto text = out.str();
    check::truth(text.find("SOURCES,source,") != std::string::npos, "per-source closure section");
    check::truth(text.find("LABEL_RECEIPTS,node,source,") != std::string::npos,
                 "per-source outlet receipts section");
    check::truth(text.find("SOURCE_SAMPLES,site,time,source,share,total") != std::string::npos,
                 "per-source shares on the shared sample calendar");
    check::truth(text.find("OVERLAP,site,") != std::string::npos, "overlap section header");
    check::truth(text.find("overlap,gate,") != std::string::npos, "joint crossing attributed");
    check::truth(text.find("source,red,") != std::string::npos
                 && text.find("source,blue,") != std::string::npos, "both batches named");
}

} // namespace

int main() {
    return check::main_of([] {
        advection_reference_mass();
        overlap_window_is_queryable();
        conservation_to_part_per_billion();
        diversion_stop_and_reopen();
        labeled_initial_mass();
        legacy_inputs_keep_total_basis();
        grammar_rejects_bad_labels();
        report_exposes_joint_attribution();
        std::cout << "PASS labeled source attribution, overlap and conservation\n";
    });
}
