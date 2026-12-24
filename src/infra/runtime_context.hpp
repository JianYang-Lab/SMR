#pragma once

namespace smr {

// Per-invocation execution state shared by workflows and numerical routines.
struct RuntimeContext {
    int num_threads_ = 1;
    bool mute_ = false;
};

}  // namespace smr
