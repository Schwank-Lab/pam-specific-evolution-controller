"""Run notifications: errors and status messages pushed to the operator's phone via Pushover.

Set PUSHOVER_APP_TOKEN and PUSHOVER_USER_KEY (see .env.example) to receive them; without both,
messages are only logged.
"""
import logging
import os

from pushover import Pushover

logger = logging.getLogger('spcas9ps')


class Pager:

    def __init__(self, app_token: str, user_key: str):
        assert app_token and user_key, 'Pager needs both a Pushover app token and a user key'
        self._po = Pushover(token=app_token)
        self._user_key = user_key

    def send_error(self, message):
        try:
            self._po.message(user=self._user_key, message=message, title="Hamilton Error")
        except:
            logging.exception('Failed to send error message')

    def send_info(self, message):
        try:
            self._po.message(user=self._user_key, message=message, title="Hamilton Info")
        except:
            logging.exception('Failed to send info message')


class LogPager:
    """Stands in for Pager when Pushover isn't configured."""

    def send_error(self, message):
        logger.error(f'Pager: {message}')

    def send_info(self, message):
        logger.info(f'Pager: {message}')


def pager_from_env():
    app_token = os.environ.get('PUSHOVER_APP_TOKEN')
    user_key = os.environ.get('PUSHOVER_USER_KEY')
    assert (app_token is None) == (user_key is None), 'Set both PUSHOVER_APP_TOKEN and PUSHOVER_USER_KEY, or neither.'
    if app_token is None:
        return LogPager()
    return Pager(app_token, user_key)


if __name__ == '__main__':
    from dotenv import load_dotenv
    load_dotenv()
    pager_from_env().send_info('Hello world!')
