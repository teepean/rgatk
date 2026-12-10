// SPDX-License-Identifier: GPL-3.0-or-later
//! `java.util.PriorityQueue` poll order (including among comparator-equal elements) and the tie
//! choice of `Stream.max` / `Stream.min` / `Collections.max` / `Collections.min`.
//!
//! Sources: the clean-room behaviour specification
//! `docs/superpowers/research/2026-12-05-java-behaviour-specs/priority-queue.md` (sections 1-8),
//! itself written from the Java SE 17 API documentation and black-box jshell experiments. No
//! OpenJDK source was consulted. Rust's `BinaryHeap` has a different tie order and must not be
//! used where Java's order reaches output.

use std::cmp::Ordering;

type Comparator<T> = Box<dyn Fn(&T, &T) -> Ordering + Send + Sync>;

/// A binary min-heap over a `Vec<T>` with Java's exact tie behaviour.
///
/// The comparator is a boxed `Fn(&T, &T) -> Ordering + Send + Sync` (it may capture state, but
/// GATK's comparators capture nothing), so a queue of `Send` elements can move between threads.
/// It must be consistent, as Java requires. For `f64` keys use a total order (`Double.compare`), never `partial_cmp`.
///
/// The `PriorityQueue(int)` capacity has no effect on order and is not modelled.
pub struct JavaPriorityQueue<T> {
    a: Vec<T>,
    cmp: Comparator<T>,
}

impl<T> JavaPriorityQueue<T> {
    /// `new PriorityQueue<>(comparator)`. For natural order pass `|a, b| a.cmp(b)`.
    pub fn new(cmp: impl Fn(&T, &T) -> Ordering + Send + Sync + 'static) -> Self {
        JavaPriorityQueue {
            a: Vec::new(),
            cmp: Box::new(cmp),
        }
    }

    /// `size()`.
    pub fn len(&self) -> usize {
        self.a.len()
    }

    /// `isEmpty()`.
    pub fn is_empty(&self) -> bool {
        self.a.is_empty()
    }

    /// `peek()`: the root, `None` when empty.
    pub fn peek(&self) -> Option<&T> {
        self.a.first()
    }

    /// `iterator()` / `forEach` / `stream()` / `toArray()`: internal array order (not sorted).
    pub fn iter(&self) -> std::slice::Iter<'_, T> {
        self.a.iter()
    }

    /// `add` / `offer`: the new element rises only past strictly greater ancestors.
    pub fn add(&mut self, x: T) {
        self.a.push(x);
        let i = self.a.len() - 1;
        self.sift_up(i);
    }

    /// `addAll`: `add` for each element in iteration order.
    pub fn add_all(&mut self, xs: impl IntoIterator<Item = T>) {
        for x in xs {
            self.add(x);
        }
    }

    /// `poll()`: removes the root; the last element sinks from slot 0.
    pub fn poll(&mut self) -> Option<T> {
        if self.a.is_empty() {
            return None;
        }
        let last = self.a.pop().expect("non-empty");
        if self.a.is_empty() {
            return Some(last);
        }
        let result = std::mem::replace(&mut self.a[0], last);
        self.sift_down(0);
        Some(result)
    }

    /// `remove(Object)`: removes the lowest-index element for which `is_match` holds (Java
    /// `equals`, not the comparator). Returns whether one was found.
    pub fn remove_first(&mut self, is_match: impl Fn(&T) -> bool) -> bool {
        let Some(i) = self.a.iter().position(is_match) else {
            return false;
        };
        let last = self.a.len() - 1;
        if i == last {
            self.a.pop();
            return true;
        }
        self.a.swap(i, last);
        self.a.pop();
        // The old last element now sits at slot i: sink it; if it did not move, raise it.
        self.sift_down(i);
        self.sift_up(i);
        true
    }

    fn sift_up(&mut self, mut i: usize) {
        while i > 0 {
            let p = (i - 1) / 2;
            if (self.cmp)(&self.a[i], &self.a[p]) != Ordering::Less {
                break;
            }
            self.a.swap(i, p);
            i = p;
        }
    }

    fn sift_down(&mut self, mut i: usize) {
        let n = self.a.len();
        loop {
            let l = 2 * i + 1;
            if l >= n {
                break;
            }
            let mut c = l;
            if l + 1 < n && (self.cmp)(&self.a[l + 1], &self.a[l]) == Ordering::Less {
                c = l + 1;
            }
            if (self.cmp)(&self.a[i], &self.a[c]) != Ordering::Greater {
                break;
            }
            self.a.swap(i, c);
            i = c;
        }
    }
}

/// `Stream.max(cmp)` / `Collections.max(c, cmp)`: the FIRST of the greatest elements in encounter
/// order (replace the candidate only on a strictly greater element). `None` when empty
/// (`Optional.empty()`; `Collections.max` would throw).
pub fn stream_max_by<'a, T: 'a>(
    items: impl IntoIterator<Item = &'a T>,
    cmp: impl Fn(&T, &T) -> Ordering,
) -> Option<&'a T> {
    let mut best: Option<&T> = None;
    for x in items {
        match best {
            Some(b) if cmp(x, b) != Ordering::Greater => {}
            _ => best = Some(x),
        }
    }
    best
}

/// `Stream.min(cmp)` / `Collections.min(c, cmp)` (GATK's `AlleleFilteringHC`): the FIRST of the
/// least elements in encounter order (replace only on a strictly smaller element).
pub fn stream_min_by<'a, T: 'a>(
    items: impl IntoIterator<Item = &'a T>,
    cmp: impl Fn(&T, &T) -> Ordering,
) -> Option<&'a T> {
    let mut best: Option<&T> = None;
    for x in items {
        match best {
            Some(b) if cmp(x, b) != Ordering::Less => {}
            _ => best = Some(x),
        }
    }
    best
}
