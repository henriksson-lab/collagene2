use std::{
    cell::{Cell, RefCell},
    rc::Rc,
};
use wasm_bindgen::{JsCast, JsValue, closure::Closure};
use web_sys::{Event, EventTarget, IdbDatabase, IdbRequest, IdbTransaction, IdbTransactionMode};

/// Detach before dropping the Rust closure, including when an awaiting future is
/// cancelled. IndexedDB retains JavaScript callbacks independently of that future.
struct Listener {
    target: EventTarget,
    name: &'static str,
    callback: Closure<dyn Fn(Event)>,
}
impl Listener {
    fn new(
        target: &EventTarget,
        name: &'static str,
        callback: impl Fn(Event) + 'static,
    ) -> Result<Self, String> {
        let callback = Closure::<dyn Fn(Event)>::new(callback);
        target
            .add_event_listener_with_callback(name, callback.as_ref().unchecked_ref())
            .map_err(|_| "Cannot observe browser database operation".to_string())?;
        Ok(Self {
            target: target.clone(),
            name,
            callback,
        })
    }
    fn detach(&self) {
        let _ = self
            .target
            .remove_event_listener_with_callback(self.name, self.callback.as_ref().unchecked_ref());
    }
}
impl Drop for Listener {
    fn drop(&mut self) {
        self.detach();
    }
}

async fn request(request: &IdbRequest) -> Result<JsValue, String> {
    let (tx, rx) = futures_channel::oneshot::channel();
    let tx = Rc::new(RefCell::new(Some(tx)));
    let _success = {
        let tx = tx.clone();
        let observed = request.clone();
        Listener::new(request.unchecked_ref(), "success", move |_| {
            let sender = tx.borrow_mut().take();
            if let Some(sender) = sender {
                let _ = sender.send(
                    observed
                        .result()
                        .map_err(|_| "Browser database request failed".into()),
                );
            }
        })?
    };
    let _error = {
        let tx = tx.clone();
        Listener::new(request.unchecked_ref(), "error", move |_| {
            let sender = tx.borrow_mut().take();
            if let Some(sender) = sender {
                let _ = sender.send(Err("Browser database request failed".into()));
            }
        })?
    };
    rx.await
        .map_err(|_| "Browser database request was interrupted".to_string())?
}
pub async fn open() -> Result<IdbDatabase, String> {
    let factory = web_sys::window()
        .ok_or("No browser window")?
        .indexed_db()
        .map_err(|_| "IndexedDB is unavailable")?
        .ok_or("IndexedDB is unavailable")?;
    let open = factory
        .open_with_u32("collagene-preferences", 1)
        .map_err(|_| "Cannot open browser database")?;
    let _upgrade = {
        let observed = open.clone();
        Listener::new(open.unchecked_ref(), "upgradeneeded", move |_| {
            if let Ok(db) = observed.result().and_then(|v| v.dyn_into::<IdbDatabase>()) {
                let _ = db.create_object_store("preferences");
            }
        })?
    };
    let result = request(open.unchecked_ref()).await;
    result?
        .dyn_into::<IdbDatabase>()
        .map_err(|_| "Invalid database connection".into())
}
/// Own terminal observers before queueing work. Cancellation aborts a pending
/// write; only `complete` acknowledges commit, and `abort` acknowledges failure.
struct TransactionCompletion {
    transaction: IdbTransaction,
    complete: Listener,
    abort: Listener,
    finished: Rc<Cell<bool>>,
    receiver: futures_channel::oneshot::Receiver<Result<(), String>>,
}
impl TransactionCompletion {
    fn new(transaction: &IdbTransaction) -> Result<Self, String> {
        let result = (|| {
            let (sender, receiver) = futures_channel::oneshot::channel();
            let sender = Rc::new(RefCell::new(Some(sender)));
            let finished = Rc::new(Cell::new(false));
            let complete = {
                let sender = sender.clone();
                let finished = finished.clone();
                Listener::new(transaction.unchecked_ref(), "complete", move |_| {
                    finished.set(true);
                    let sender = sender.borrow_mut().take();
                    if let Some(sender) = sender {
                        let _ = sender.send(Ok(()));
                    }
                })?
            };
            let abort = {
                let sender = sender.clone();
                let finished = finished.clone();
                Listener::new(transaction.unchecked_ref(), "abort", move |_| {
                    finished.set(true);
                    let sender = sender.borrow_mut().take();
                    if let Some(sender) = sender {
                        let _ = sender.send(Err("Could not save view preferences".into()));
                    }
                })?
            };
            Ok(Self {
                transaction: transaction.clone(),
                complete,
                abort,
                finished,
                receiver,
            })
        })();
        if result.is_err() {
            let _ = transaction.abort();
        }
        result
    }
    async fn committed(mut self) -> Result<(), String> {
        (&mut self.receiver)
            .await
            .map_err(|_| "View preference operation interrupted".to_string())?
    }
}
impl Drop for TransactionCompletion {
    fn drop(&mut self) {
        self.complete.detach();
        self.abort.detach();
        if !self.finished.get() {
            let _ = self.transaction.abort();
        }
    }
}
const VIEW_PREFERENCES_KEY: &str = "view-preferences-v1";
const MAX_VIEW_PREFERENCES_BYTES: usize = 1024;

/// Display settings occupy their own bounded record. Read a genuine typed
/// array; never coerce arbitrary stored JS values.
pub async fn load_view_preferences(db: &IdbDatabase) -> Result<Option<Vec<u8>>, String> {
    let tx = db
        .transaction_with_str("preferences")
        .map_err(|_| "Cannot read workspace view preferences")?;
    let completion = TransactionCompletion::new(&tx)?;
    let pending = (|| {
        tx.object_store("preferences")
            .map_err(|_| "Cannot access workspace view preference store")?
            .get(&JsValue::from_str(VIEW_PREFERENCES_KEY))
            .map_err(|_| "Cannot read workspace view preference record")
    })();
    let pending = match pending {
        Ok(pending) => pending,
        Err(error) => {
            let _ = tx.abort();
            return Err(error.into());
        }
    };
    let value = match request(&pending).await {
        Ok(value) => value,
        Err(error) => {
            let _ = tx.abort();
            return Err(error);
        }
    };
    completion
        .committed()
        .await
        .map_err(|_| "Workspace view preference read did not complete")?;
    if value.is_undefined() {
        return Ok(None);
    }
    let bytes = value
        .dyn_into::<js_sys::Uint8Array>()
        .map_err(|_| "Workspace view preferences are not a byte array")?;
    if bytes.length() as usize > MAX_VIEW_PREFERENCES_BYTES {
        return Err("Workspace view preferences exceed 1024 bytes".into());
    }
    Ok(Some(bytes.to_vec()))
}

/// Save only the independent preference key. Completion, rather than request
/// queueing, is the success point; synchronous request failures abort explicitly.
pub async fn save_view_preferences(db: &IdbDatabase, bytes: &[u8]) -> Result<(), String> {
    if bytes.len() > MAX_VIEW_PREFERENCES_BYTES {
        return Err("Workspace view preferences exceed 1024 bytes".into());
    }
    let tx = db
        .transaction_with_str_and_mode("preferences", IdbTransactionMode::Readwrite)
        .map_err(|_| "Cannot start workspace view preference save")?;
    let completion = TransactionCompletion::new(&tx)?;
    let queued = (|| {
        tx.object_store("preferences")
            .map_err(|_| "Cannot access workspace view preference store")?
            .put_with_key(
                &js_sys::Uint8Array::from(bytes),
                &JsValue::from_str(VIEW_PREFERENCES_KEY),
            )
            .map_err(|_| "Cannot write workspace view preferences")?;
        Ok::<_, &str>(())
    })();
    if let Err(error) = queued {
        let _ = tx.abort();
        return Err(error.into());
    }
    completion
        .committed()
        .await
        .map_err(|_| "Workspace view preference save did not complete".into())
}
