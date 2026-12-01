import { useEffect, useState } from 'react';

/**
 * `value`, updated only after it has stopped changing for `delayMs`. Used so that typing a
 * genome size sends one preview request, not one per keystroke (the first preview parses
 * the whole upload on the server).
 */
export function useDebouncedValue<T>(value: T, delayMs: number): T {
  const [debounced, setDebounced] = useState(value);
  useEffect(() => {
    const timer = setTimeout(() => {
      setDebounced(value);
    }, delayMs);
    return () => {
      clearTimeout(timer);
    };
  }, [value, delayMs]);
  return debounced;
}
