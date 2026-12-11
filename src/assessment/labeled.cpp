#include "drain/engine.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <locale>
#include <ostream>
#include <stdexcept>
#include <string>
#include <utility>

namespace drain {
namespace {

constexpr Index bulk = static_cast<Index>(-1);
constexpr double reconciliation_tolerance = 1e-9;

bool agree(double expected, double actual) {
    const double scale = std::max({1.0, std::abs(expected), std::abs(actual)});
    return std::abs(expected - actual) <= reconciliation_tolerance * scale;
}

// Rebuilds the scenario so a single material remains. Keeping every declared
// source name leaves the labeled rehearsal on the joint multi-source path.
Scenario material_scenario(const Scenario& s, Index wanted) {
    Scenario out = s;
    out.initial.clear();
    for (const auto& init : s.initial) {
        if (init.label == wanted) {
            Initial kept = init;
            kept.label = bulk;
            out.initial.push_back(kept);
        }
    }
    for (auto& phase : out.phases) {
        for (Index i = 0; i < s.nodes.size(); ++i) {
            const Index label = phase.source_label.empty() ? bulk : phase.source_label[i];
            if (label != wanted) {
                phase.source[i] = 0;
            }
        }
        phase.source_label.clear();
    }
    if (wanted == bulk) {
        out.sources.clear();
    }
    return out;
}

double material_injected(const Scenario& s, Index wanted) {
    double total = 0;
    double previous = 0;
    for (const auto& phase : s.phases) {
        const double duration = phase.end - previous;
        for (Index i = 0; i < s.nodes.size(); ++i) {
            if (s.nodes[i].role != Role::inlet) {
                continue;
            }
            const Index label = phase.source_label.empty() ? bulk : phase.source_label[i];
            if (label == wanted) {
                double water = 0;
                for (const auto edge : s.nodes[i].outgoing) {
                    water += phase.flow[edge];
                }
                total += water * duration * phase.source[i];
            }
        }
        previous = phase.end;
    }
    for (const auto& init : s.initial) {
        if (init.label == wanted) {
            const auto& reach = s.reaches[init.reach];
            for (Index i = 0; i < reach.cells; ++i) {
                // Cell averages match initial_field's volume weighting.
                double value = init.first;
                if (init.shape == Shape::patch || init.shape == Shape::cosine) {
                    const double dx = reach.width();
                    const double left = static_cast<double>(i) * dx;
                    const double right = left + dx;
                    if (init.shape == Shape::patch) {
                        const double overlap = std::max(
                            0.0, std::min(right, init.third) - std::max(left, init.second));
                        value = init.first * std::min(1.0, overlap / dx);
                    } else {
                        const double pi = std::acos(-1.0);
                        const double periodic = reach.from == reach.to ? 2.0 : 1.0;
                        const double k = periodic * pi * init.third / reach.length;
                        value = init.first
                            + init.second * (std::sin(k * right) - std::sin(k * left)) / (k * dx);
                    }
                }
                total += value * reach.volume();
            }
        }
    }
    return total;
}

void require_nonnegative(const Field& state, const std::string& material) {
    for (double value : state) {
        if (!std::isfinite(value) || value < -1e-12) {
            throw std::runtime_error("tracer source " + material + " produced a negative share");
        }
    }
}

LabelReceipt make_receipt(Index node, const Result& run) {
    LabelReceipt receipt;
    receipt.node = node;
    receipt.received.reserve(run.phases.size());
    for (const auto& stage : run.phases) {
        receipt.received.push_back(stage.totals[node].received);
    }
    return receipt;
}

// The joint total is the linear superposition of every material field, so the
// source shares add to exactly the reported total concentration, inventory,
// boundary receipt and site reading of this single rehearsal.
Result assemble_total(const Scenario& s, const std::vector<Result>& runs) {
    Result total;
    if (runs.empty()) {
        return total;
    }
    total.cells = s.cells;
    total.steps = runs.front().steps;
    total.time = runs.front().time;
    total.final_state.assign(s.cells, 0);
    total.inventory.assign(s.reaches.size(), 0);
    for (const Result& run : runs) {
        for (Index cell = 0; cell < s.cells; ++cell) {
            total.final_state[cell] += run.final_state[cell];
        }
        for (Index r = 0; r < s.reaches.size(); ++r) {
            total.inventory[r] += run.inventory[r];
        }
        total.balance.initial += run.balance.initial;
        total.balance.supplied += run.balance.supplied;
        total.balance.received += run.balance.received;
        total.balance.stored += run.balance.stored;
        total.balance.error += run.balance.error;
    }

    total.totals.resize(s.nodes.size());
    for (Index node = 0; node < s.nodes.size(); ++node) {
        for (const Result& run : runs) {
            total.totals[node].supplied += run.totals[node].supplied;
            total.totals[node].received += run.totals[node].received;
        }
    }

    total.phases.reserve(s.phases.size());
    for (Index phase = 0; phase < s.phases.size(); ++phase) {
        PhaseResult stage;
        stage.end = runs.front().phases[phase].end;
        stage.steps = runs.front().phases[phase].steps;
        stage.totals.resize(s.nodes.size());
        for (const Result& run : runs) {
            const auto& part = run.phases[phase];
            stage.balance.initial += part.balance.initial;
            stage.balance.supplied += part.balance.supplied;
            stage.balance.received += part.balance.received;
            stage.balance.stored += part.balance.stored;
            stage.balance.error += part.balance.error;
            for (Index node = 0; node < s.nodes.size(); ++node) {
                stage.totals[node].supplied += part.totals[node].supplied;
                stage.totals[node].received += part.totals[node].received;
            }
        }
        total.phases.push_back(std::move(stage));
    }

    total.series.reserve(s.sites.size());
    for (Index site = 0; site < s.sites.size(); ++site) {
        SiteSeries joined;
        const Index rows = runs.front().series[site].readings.size();
        joined.readings.reserve(rows);
        for (Index row = 0; row < rows; ++row) {
            Reading reading;
            reading.time = runs.front().series[site].readings[row].time;
            for (const Result& run : runs) {
                reading.value += run.series[site].readings[row].value;
            }
            joined.readings.push_back(reading);
        }
        for (Index row = 0; row < joined.readings.size(); ++row) {
            const Reading& reading = joined.readings[row];
            // Match Observer: the first reading seeds the peak, after which
            // only a strictly larger value replaces it (earliest equal peak).
            if (row == 0 || joined.maximum < reading.value) {
                joined.maximum = reading.value;
                joined.maximum_time = reading.time;
            }
        }
        for (Index row = 1; row < joined.readings.size(); ++row) {
            const auto& previous = joined.readings[row - 1];
            const auto& next = joined.readings[row];
            joined.exposure += (next.time - previous.time) * (previous.value + next.value) / 2;
        }
        const double threshold = s.sites[site].threshold;
        joined.arrival = -1;
        for (Index row = 0; row < joined.readings.size(); ++row) {
            if (joined.readings[row].value >= threshold) {
                if (row == 0) {
                    joined.arrival = joined.readings[0].time;
                } else {
                    const auto& before = joined.readings[row - 1];
                    const auto& after = joined.readings[row];
                    if (after.value >= threshold && before.value < threshold) {
                        const double factor = (threshold - before.value) / (after.value - before.value);
                        joined.arrival = before.time + factor * (after.time - before.time);
                    }
                }
                break;
            }
        }
        total.series.push_back(std::move(joined));
    }
    return total;
}

} // namespace

bool is_labeled(const Scenario& scenario) {
    return !scenario.sources.empty();
}

LabeledResult rehearse_labeled(const Scenario& scenario) {
    if (!is_labeled(scenario)) {
        throw std::logic_error("scenario declares no tracer sources");
    }

    LabeledResult labeled;
    const Index source_count = scenario.sources.size();
    std::vector<Index> labels;
    labels.reserve(source_count + 1);
    for (Index i = 0; i < source_count; ++i) {
        labels.push_back(i);
    }
    labels.push_back(bulk);

    // Every material advances on the same phase and observation calendar.
    std::vector<Result> runs;
    runs.reserve(labels.size());
    for (Index label : labels) {
        runs.push_back(rehearse(material_scenario(scenario, label)));
    }

    // The joint total is the linear superposition of the material fields, so
    // the shares and the total describe the same outlet receipt by construction.
    labeled.total = assemble_total(scenario, runs);

    double share_initial = 0;
    double share_supplied = 0;
    double share_received = 0;
    double share_stored = 0;
    Field share_state(scenario.cells, 0);

    labeled.labels.reserve(labels.size());
    labeled.ledgers.reserve(labels.size());
    for (Index m = 0; m < labels.size(); ++m) {
        const Index label = labels[m];
        const std::string name = label == bulk ? bulk_name : scenario.sources[label];
        const Result& run = runs[m];
        require_nonnegative(run.final_state, name);

        LabelInfo info;
        info.name = name;
        info.label = label;
        info.injected = material_injected(scenario, label);
        info.active = info.injected > 0 || run.balance.initial > 0;
        labeled.labels.push_back(info);

        LabelLedger ledger;
        ledger.name = name;
        ledger.label = label;
        ledger.closure = run.balance;
        ledger.inventory = run.inventory;
        ledger.series = run.series;
        for (Index node = 0; node < scenario.nodes.size(); ++node) {
            if (scenario.nodes[node].role == Role::outlet) {
                ledger.receipts.push_back(make_receipt(node, run));
            }
        }
        labeled.ledgers.push_back(std::move(ledger));

        share_initial += run.balance.initial;
        share_supplied += run.balance.supplied;
        share_received += run.balance.received;
        share_stored += run.balance.stored;
        for (Index cell = 0; cell < scenario.cells; ++cell) {
            share_state[cell] += run.final_state[cell];
        }
    }

    // Reconciliation is checked against the assembled total at floating-point
    // scale: source sums must equal the same total concentration, inventory
    // and received mass reported for the joint rehearsal.
    const auto& total = labeled.total;
    if (!agree(total.balance.initial, share_initial) ||
        !agree(total.balance.supplied, share_supplied) ||
        !agree(total.balance.received, share_received) ||
        !agree(total.balance.stored, share_stored)) {
        throw std::runtime_error("tracer source shares do not reconcile with the joint total");
    }
    for (Index cell = 0; cell < scenario.cells; ++cell) {
        if (!agree(total.final_state[cell], share_state[cell])) {
            throw std::runtime_error("tracer source concentrations do not sum to the joint field");
        }
    }
    for (Index r = 0; r < scenario.reaches.size(); ++r) {
        double reach_store = 0;
        for (const Result& run : runs) {
            reach_store += run.inventory[r];
        }
        if (!agree(total.inventory[r], reach_store)) {
            throw std::runtime_error("tracer source inventories do not match the joint store");
        }
    }
    for (Index site = 0; site < scenario.sites.size(); ++site) {
        const auto& joined = total.series[site].readings;
        for (const Result& run : runs) {
            if (run.series[site].readings.size() != joined.size()) {
                throw std::runtime_error("tracer source observations lost a shared sample time");
            }
        }
        for (Index row = 0; row < joined.size(); ++row) {
            double share_sum = 0;
            for (const Result& run : runs) {
                const double value = run.series[site].readings[row].value;
                if (value < 0) {
                    throw std::runtime_error("negative tracer share at monitoring site");
                }
                share_sum += value;
            }
            if (!agree(joined[row].value, share_sum)) {
                throw std::runtime_error("site shares do not match the joint total concentration");
            }
        }
    }

    // Overlap windows: the joint reading crosses the threshold while every
    // individual labeled source alone stays under it. This is only a
    // reviewable joint attribution when at least two sources are present.
    if (source_count < 2) {
        return labeled;
    }
    for (Index site = 0; site < scenario.sites.size(); ++site) {
        const double threshold = scenario.sites[site].threshold;
        OverlapWindow window;
        window.site = site;
        window.start = -1;
        window.end = -1;
        window.peak_time = -1;
        window.peak_total = 0;
        window.peak_shares.assign(source_count, 0);
        const auto& joined = total.series[site].readings;
        for (Index row = 0; row < joined.size(); ++row) {
            const double sum = joined[row].value;
            std::vector<double> shares(source_count, 0);
            bool each_under = true;
            for (Index m = 0; m < source_count; ++m) {
                shares[m] = runs[m].series[site].readings[row].value;
                if (shares[m] >= threshold) {
                    each_under = false;
                }
            }
            if (sum >= threshold && each_under) {
                if (window.start < 0) {
                    window.start = joined[row].time;
                }
                window.end = joined[row].time;
                if (sum > window.peak_total) {
                    window.peak_total = sum;
                    window.peak_time = joined[row].time;
                    window.peak_shares = shares;
                }
            }
        }
        if (window.start >= 0) {
            labeled.overlaps.push_back(std::move(window));
        }
    }

    return labeled;
}

void write_labeled_report(std::ostream& output, const Scenario& scenario,
                          const LabeledResult& result) {
    output.imbue(std::locale::classic());
    output << std::setprecision(15);
    // The joint total keeps the established report and totals for review.
    write_report(output, scenario, result.total);

    output << "SOURCES,source,injected,initial,supplied,received,stored,error\n";
    for (const auto& ledger : result.ledgers) {
        output << "source," << ledger.name << ',' << ledger.closure.initial + ledger.closure.supplied
            << ',' << ledger.closure.initial << ',' << ledger.closure.supplied << ','
            << ledger.closure.received << ',' << ledger.closure.stored << ','
            << ledger.closure.error << '\n';
    }

    output << "LABEL_INVENTORY,reach,source,stored\n";
    for (Index r = 0; r < scenario.reaches.size(); ++r) {
        for (const auto& ledger : result.ledgers) {
            output << "reach," << scenario.reaches[r].id << ',' << ledger.name << ','
                << ledger.inventory[r] << '\n';
        }
    }

    output << "LABEL_RECEIPTS,node,source,start,end,received\n";
    for (const auto& ledger : result.ledgers) {
        for (const auto& receipt : ledger.receipts) {
            double start = 0;
            for (Index phase = 0; phase < receipt.received.size(); ++phase) {
                const double previous = phase == 0 ? 0 : receipt.received[phase - 1];
                const double end = result.total.phases[phase].end;
                output << "receipt," << scenario.nodes[receipt.node].id << ',' << ledger.name
                    << ',' << start << ',' << end << ','
                    << receipt.received[phase] - previous << '\n';
                start = end;
            }
        }
    }

    output << "SOURCE_SAMPLES,site,time,source,share,total\n";
    for (Index site = 0; site < scenario.sites.size(); ++site) {
        const auto& joined = result.total.series[site].readings;
        for (Index row = 0; row < joined.size(); ++row) {
            for (const auto& ledger : result.ledgers) {
                if (ledger.label == bulk) {
                    continue;
                }
                output << "sample," << scenario.sites[site].id << ',' << joined[row].time << ','
                    << ledger.name << ',' << ledger.series[site].readings[row].value << ','
                    << joined[row].value << '\n';
            }
        }
    }

    output << "OVERLAP,site,start,end,threshold,peak_time,peak_total";
    for (const auto& name : scenario.sources) {
        output << ',' << name;
    }
    output << '\n';
    for (const auto& window : result.overlaps) {
        output << "overlap," << scenario.sites[window.site].id << ',' << window.start << ','
            << window.end << ',' << scenario.sites[window.site].threshold << ','
            << window.peak_time << ',' << window.peak_total;
        for (double share : window.peak_shares) {
            output << ',' << share;
        }
        output << '\n';
    }
}

} // namespace drain
